# DESeq2 on one tissue's bulk RNA-seq (results/bulk_rnaseq/counts.tsv), for Figure 4: Quad by
# default (-> deseq_quad/), or any library prefix given as the argument (-> deseq_<Tissue>/).
# Follows the original submission's DESeq2 script: ~ Sex * Group * Time,
# references M / Sed / ZT16, rowSums >= 5, fitType local, poscounts, the same contrasts.
# One change: size factors use only GENCODE genes (controlGenes), because featureCounts -O
# counts host-gene reads again on the overlapping smORF rows.
# Optional second argument:
#   sva            surrogate variables (sva::svaseq on GENCODE genes, design protected, number by
#                  num.sv) added to the design -> deseq_<Tissue>_sva/ (one empirical
#                  adjustment for every tissue instead of hand-picked carryover markers)
#   muscle,lymph   marker-score covariates (z-scored log2 marker CPM, COV_MARKERS) -> deseq_<Tissue>_adj/
#   choroid        the same, for hypothalamus (choroid plexus carryover)
# Either also requires >= 10 reads in >= 3 libraries. The marker scores are always printed, and in sva
# mode correlated with each surrogate variable as a check.
#   Rscript code/analysis/deseq_quad.R [Tissue [sva | muscle,lymph]]
#   (from the project root; code/analysis/deseq_quad.R [Tissue [sva | muscle,lymph]])
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(BiocParallel)
})

IN_COUNTS <- "results/bulk_rnaseq/counts.tsv"
IN_ANNOT  <- "results/bulk_rnaseq/gene_annotation.tsv"
TISSUE    <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(TISSUE)) TISSUE <- "Quad"
COVS      <- commandArgs(trailingOnly = TRUE)[2]
COVS      <- if (is.na(COVS)) character(0) else strsplit(COVS, ",")[[1]]
SVA       <- identical(COVS, "sva")
if (SVA) COVS <- character(0)
COV_MARKERS <- list(muscle = c("Acta1", "Ckm", "Myh4", "Myl1", "Mylpf", "Tnnt3", "Tnni2", "Tnnc2", "Atp2a1", "Pvalb"),
                    lymph  = c("Ptprc", "Cd19", "Cd79a", "Ms4a1", "Cd3e", "Cd3g", "Ccl21a", "Cd52"),
                    striatum = c("Ppp1r1b", "Penk", "Drd1", "Adora2a", "Tac1"),
                    # hypothalamus: choroid plexus carryover tracks Group (Ttr > 900 CPM in 5/12 Sed, 0/12 RW;
                    # a covariate, as adipose's muscle/lymph)
                    choroid = c("Ttr", "Kl", "Folr1", "Kcnj13"),
                    mito   = "mt-")                            # prefix: the 13 mitochondrial genes
stopifnot(all(COVS %in% names(COV_MARKERS)))
OUT       <- if (TISSUE == "Quad") "results/bulk_rnaseq/deseq_quad" else paste0("results/bulk_rnaseq/deseq_", TISSUE)
if (length(COVS)) OUT <- paste0(OUT, "_adj")
if (SVA) OUT <- paste0(OUT, "_sva")
if (SVA) suppressPackageStartupMessages(library(sva))
# the Ribo-seq run whose Comprehensive smORFs the summary counts
RIBO      <- c(Quad = "muscle", Heart = "heart", Liver = "liver", Cortex = "brain", Cerebel = "brain",
               Hypothal = "brain", Kid = "kidney", Lung = "lung", BrownAdip = "bat",
               inguinWAT = "beige", epididWAT = "wat")[TISSUE]
dir.create(OUT, showWarnings = FALSE)
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))

# --- counts + colData (parsed from <Tissue>_<Sex>_<Group>_<Time>_S#) ---------------------
cts <- fread(IN_COUNTS, sep = "\t", data.table = FALSE)
rownames(cts) <- cts$gene_id
cts <- as.matrix(cts[, grep(paste0("^", TISSUE, "_"), colnames(cts))])
# QC exclusions (sex check, foreign-tissue carryover)
excl <- fread("results/bulk_rnaseq/excluded_libraries.tsv", sep = "\t", data.table = FALSE)$sample
cat(sprintf("excluded (excluded_libraries.tsv): %s\n", paste(intersect(excl, colnames(cts)), collapse = ", ")))
cts <- cts[, !colnames(cts) %in% excl]
annot <- fread(IN_ANNOT, sep = "\t", data.table = FALSE)
stopifnot(identical(annot$gene_id, rownames(cts)))

parts <- do.call(rbind, strsplit(colnames(cts), "_"))
coldata <- data.frame(Sex = parts[, 2], Group = parts[, 3], Time = parts[, 4],
                      row.names = colnames(cts))
coldata$Sex   <- relevel(factor(coldata$Sex), ref = "M")
coldata$Group <- relevel(factor(coldata$Group), ref = "Sed")
coldata$Time  <- relevel(factor(coldata$Time), ref = "ZT16")
cells <- table(interaction(coldata$Sex, coldata$Group, coldata$Time))
print(cells)
stopifnot(length(cells) == 8, all(cells >= 2))   # 3 per cell, minus QC exclusions

# carryover scores: z-scored log2(mean CPM + 1) of each marker set (GENCODE rows, library CPM)
cpm_all <- t(t(cts) / colSums(cts)) * 1e6
marker_score <- list()
for (cv in names(COV_MARKERS)) {
  m <- COV_MARKERS[[cv]]
  rows <- annot$gene_type != "smORF" & (if (identical(m, "mt-")) startsWith(annot$gene_name, "mt-")
                                         else annot$gene_name %in% m)
  stopifnot(identical(m, "mt-") || sum(rows) == length(m))
  sc <- log2(colMeans(cpm_all[rows, , drop = FALSE]) + 1)
  marker_score[[cv]] <- as.numeric(scale(sc))
  r2 <- sapply(c("Sex", "Group", "Time"), function(f) summary(lm(marker_score[[cv]] ~ coldata[[f]]))$r.squared)
  cat(sprintf("marker score %-8s: log2 CPM range %.1f-%.1f; R^2 vs Sex %.2f Group %.2f Time %.2f\n", cv,
              min(sc), max(sc), r2[1], r2[2], r2[3]))
}
for (cv in COVS) coldata[[cv]] <- marker_score[[cv]]

keep <- rowSums(cts) >= 5
# covariate runs: also >= 10 reads in >= 3 libraries (one group). Genes in a single library (pancreas,
# testis, kidney carryover) otherwise get unbounded LFCs that pass padj once covariates are in the model
if (length(COVS) || SVA) keep <- keep & rowSums(cts >= 10) >= 3
cts <- cts[keep, ]
annot <- annot[keep, ]
is_smorf <- annot$gene_type == "smORF"
cat(sprintf("rows kept (rowSums >= 5): %d of %d (%d GENCODE, %d smORF)\n",
            sum(keep), length(keep), sum(!is_smorf), sum(is_smorf)))

# --- fit ---------------------------------------------------------------------------------
if (SVA) {
  # svaseq on GENCODE size-factor-normalized counts (smORF rows repeat host reads under -O)
  d0 <- DESeqDataSetFromMatrix(cts, coldata, design = ~ Sex * Group * Time)
  d0 <- estimateSizeFactors(d0, type = "poscounts", controlGenes = which(!is_smorf))
  dat <- counts(d0, normalized = TRUE)[!is_smorf, ]
  dat <- dat[rowMeans(dat) > 1, ]
  mod  <- model.matrix(~ Sex * Group * Time, coldata)
  mod0 <- model.matrix(~ 1, coldata)
  set.seed(1)
  n_sv <- num.sv(log2(dat + 1), mod, method = "be")
  cat(sprintf("num.sv (be): %d surrogate variable(s) on %d GENCODE genes\n", n_sv, nrow(dat)))
  if (n_sv > 0) {
    sv <- svaseq(dat, mod, mod0, n.sv = n_sv)$sv
    sv <- matrix(sv, ncol = n_sv)
    for (k in seq_len(n_sv)) {
      coldata[[paste0("SV", k)]] <- sv[, k]
      rs <- sapply(marker_score, function(x) cor(x, sv[, k]))
      r2 <- sapply(c("Sex", "Group", "Time"), function(f) summary(lm(sv[, k] ~ coldata[[f]]))$r.squared)
      cat(sprintf("  SV%d: R^2 vs Sex %.2f Group %.2f Time %.2f | cor with %s\n", k, r2[1], r2[2], r2[3],
                  paste(sprintf("%s %+.2f", names(rs), rs), collapse = ", ")))
    }
    COVS <- paste0("SV", seq_len(n_sv))
  }
}
design_f <- as.formula(paste("~", paste(c(COVS, "Sex * Group * Time"), collapse = " + ")))
print(design_f)
dds <- DESeqDataSetFromMatrix(cts, coldata, design = design_f)
dds <- estimateSizeFactors(dds, type = "poscounts", controlGenes = which(!is_smorf))
print(round(sizeFactors(dds), 3))
dds <- DESeq(dds, fitType = "local", parallel = TRUE)
saveRDS(dds, file.path(OUT, sprintf("%s_dds.rds", tolower(TISSUE))))

# --- contrasts (example_deseq.R:278-331) -------------------------------------------------
coef_names <- resultsNames(dds)
print(coef_names)
need <- c("Sex_F_vs_M", "Group_RW_vs_Sed", "Time_ZT4_vs_ZT16", "SexF.GroupRW",
          "SexF.TimeZT4", "GroupRW.TimeZT4", "SexF.GroupRW.TimeZT4")
stopifnot(all(need %in% coef_names))

make_contrast <- function(coefficients, weights) {
  contrast <- setNames(rep(0, length(coef_names)), coef_names)
  contrast[coefficients] <- weights
  contrast
}
# equal-cell-weighted marginal effects across the other two factors
w <- c(1, 0.5, 0.5, 0.25)
exercise_main <- make_contrast(c("Group_RW_vs_Sed", "GroupRW.TimeZT4", "SexF.GroupRW", "SexF.GroupRW.TimeZT4"), w)
time_main     <- make_contrast(c("Time_ZT4_vs_ZT16", "GroupRW.TimeZT4", "SexF.TimeZT4", "SexF.GroupRW.TimeZT4"), w)
sex_main      <- make_contrast(c("Sex_F_vs_M", "SexF.GroupRW", "SexF.TimeZT4", "SexF.GroupRW.TimeZT4"), w)

res_list <- list(
  Exercise_main = results(dds, contrast = exercise_main),
  Time_main     = results(dds, contrast = time_main),
  Sex_main      = results(dds, contrast = sex_main),

  Exercise_ZT_Interaction       = results(dds, name = "GroupRW.TimeZT4"),
  Sex_Exercise_Interaction      = results(dds, name = "SexF.GroupRW"),
  Sex_Time_Interaction          = results(dds, name = "SexF.TimeZT4"),
  Sex_Exercise_Time_Interaction = results(dds, name = "SexF.GroupRW.TimeZT4"),

  Exercise_Male_ZT16   = results(dds, name = "Group_RW_vs_Sed"),
  Exercise_Male_ZT4    = results(dds, contrast = list(c("Group_RW_vs_Sed", "GroupRW.TimeZT4"))),
  Exercise_Female_ZT16 = results(dds, contrast = list(c("Group_RW_vs_Sed", "SexF.GroupRW"))),
  Exercise_Female_ZT4  = results(dds, contrast = list(c("Group_RW_vs_Sed", "GroupRW.TimeZT4", "SexF.GroupRW", "SexF.GroupRW.TimeZT4"))),

  Time_Male_Sed   = results(dds, name = "Time_ZT4_vs_ZT16"),
  Time_Male_RW    = results(dds, contrast = list(c("Time_ZT4_vs_ZT16", "GroupRW.TimeZT4"))),
  Time_Female_Sed = results(dds, contrast = list(c("Time_ZT4_vs_ZT16", "SexF.TimeZT4"))),
  Time_Female_RW  = results(dds, contrast = list(c("Time_ZT4_vs_ZT16", "GroupRW.TimeZT4", "SexF.TimeZT4", "SexF.GroupRW.TimeZT4"))),

  Sex_Sed_ZT16 = results(dds, name = "Sex_F_vs_M"),
  Sex_Sed_ZT4  = results(dds, contrast = list(c("Sex_F_vs_M", "SexF.TimeZT4"))),
  Sex_RW_ZT16  = results(dds, contrast = list(c("Sex_F_vs_M", "SexF.GroupRW"))),
  Sex_RW_ZT4   = results(dds, contrast = list(c("Sex_F_vs_M", "SexF.GroupRW", "SexF.TimeZT4", "SexF.GroupRW.TimeZT4")))
)

# sanity: each per-cell exercise LFC tracks the raw log2 ratio of the cell means
nc <- counts(dds, normalized = TRUE)
for (s in c("M", "F")) for (t in c("ZT4", "ZT16")) {
  rw  <- rowMeans(nc[, coldata$Sex == s & coldata$Group == "RW"  & coldata$Time == t])
  sed <- rowMeans(nc[, coldata$Sex == s & coldata$Group == "Sed" & coldata$Time == t])
  r <- res_list[[sprintf("Exercise_%s_%s", ifelse(s == "M", "Male", "Female"), t)]]
  hi <- r$baseMean > 100 & rw > 0 & sed > 0      # a zero cell leaves the MLE LFC unbounded (+-20-60)
  rho <- cor(r$log2FoldChange[hi], log2(rw[hi] + 0.5) - log2(sed[hi] + 0.5))
  cat(sprintf("Exercise %s %s: cor(LFC, log2 cell-mean ratio | baseMean > 100, both cells > 0) = %.3f\n", s, t, rho))
  if (!length(COVS) && !SVA) stopifnot(rho > 0.95)   # adjusted LFCs are not raw cell-mean ratios
}

# --- write -------------------------------------------------------------------------------
res_long <- rbindlist(lapply(names(res_list), function(nm) {
  r <- res_list[[nm]]
  data.table(gene_id = rownames(r), contrast = nm, baseMean = r$baseMean,
             log2FoldChange = r$log2FoldChange, lfcSE = r$lfcSE,
             pvalue = r$pvalue, padj = r$padj)
}))
fwrite(res_long, file.path(OUT, "results.tsv.gz"), sep = "\t")
fwrite(data.table(gene_id = rownames(nc), round(nc, 3)), file.path(OUT, "normalized_counts.tsv.gz"), sep = "\t")
fwrite(data.table(sample = colnames(dds), coldata, size_factor = sizeFactors(dds)),
       file.path(OUT, "samples.tsv"), sep = "\t")

musc <- annot$gene_id[is_smorf & vapply(strsplit(annot$comprehensive_in, ","), function(x) RIBO %in% x, logical(1))]
cat(sprintf("\npadj < 0.05 per contrast (all rows / %s-Comprehensive smORFs):\n", RIBO))
for (nm in names(res_list)) {
  p <- res_list[[nm]]$padj
  cat(sprintf("  %-30s %6d  %5d\n", nm, sum(p < 0.05, na.rm = TRUE),
              sum(p[rownames(dds) %in% musc] < 0.05, na.rm = TRUE)))
}

# --- PCA on Exercise_main padj < 0.05 (example_deseq.R:336-364) --------------------------
p <- res_list$Exercise_main$padj
sig <- rownames(dds)[!is.na(p) & p < 0.05]
cat(sprintf("\nPCA rows (Exercise_main padj < 0.05): %d\n", length(sig)))
if (length(sig) < 5) {                    # too few exercise rows for a 5-PC PCA (Quad has thousands)
  unlink(file.path(OUT, c("pca_scores.tsv", "pca_var.tsv")))
  quit(save = "no")
}
vsd <- vst(dds, blind = FALSE)
pca <- prcomp(t(assay(vsd)[sig, , drop = FALSE]), center = TRUE, scale. = TRUE)
var_exp <- pca$sdev^2 / sum(pca$sdev^2)
fwrite(data.table(sample = rownames(pca$x), coldata[rownames(pca$x), ], pca$x[, 1:5]),
       file.path(OUT, "pca_scores.tsv"), sep = "\t")
fwrite(data.table(pc = paste0("PC", seq_along(var_exp)), var_explained = var_exp, n_rows = length(sig)),
       file.path(OUT, "pca_var.tsv"), sep = "\t")
cat(sprintf("PC1 %.1f%%, PC2 %.1f%%\n", 100 * var_exp[1], 100 * var_exp[2]))
