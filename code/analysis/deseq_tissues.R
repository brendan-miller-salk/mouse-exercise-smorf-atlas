# DESeq2 across the bulk RNA-seq tissues that have matched Ribo-seq, for Figure 4 A-B.
# Ribo-seq -> bulk: heart Heart, muscle Quad, liver Liver, brain Cortex + Cerebel + Hypothal (all
# three brain regions: the brain Ribo-seq is C57BL/6 brain from GSE94982), kidney Kid, lung Lung,
# BAT BrownAdip, beige inguinWAT, WAT epididWAT.
# Conventions from deseq_quad.R: rowSums >= 5, fitType local, poscounts size factors on
# GENCODE genes only (featureCounts -O counts host-gene reads again on smORF rows).
# Design ~ Sex + Group + Time + Tissue; each tissue vs the mean of the others (<T>_vs_rest), the Ribo-seq
# groups with the brain regions and the adipose depots pooled (<G>_vs_restgroups; was <G>_vs_rest5 with five
# groups), and every pairwise tissue contrast.
# PCA: vst(blind = FALSE), the 2,000 most variable GENCODE genes, centred (as Figure 1B).
#   Rscript code/analysis/deseq_tissues.R        (from the project root; code/analysis/deseq_tissues.R)
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(BiocParallel)
})

IN_COUNTS <- "results/bulk_rnaseq/counts.tsv"
IN_ANNOT  <- "results/bulk_rnaseq/gene_annotation.tsv"
OUT       <- "results/bulk_rnaseq/deseq_tissues"
TISSUES   <- c(Heart = "heart", Quad = "muscle", Liver = "liver", Cortex = "brain", Cerebel = "brain",
               Hypothal = "brain", Kid = "kidney", Lung = "lung",
               BrownAdip = "bat", inguinWAT = "beige", epididWAT = "wat")
N_PCA     <- 2000
dir.create(OUT, showWarnings = FALSE)
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))

# --- counts + colData (parsed from <Tissue>_<Sex>_<Group>_<Time>_S#) ---------------------
cts <- fread(IN_COUNTS, sep = "\t", data.table = FALSE)
rownames(cts) <- cts$gene_id
parts_all <- sapply(strsplit(colnames(cts), "_"), `[`, 1)
cts <- as.matrix(cts[, parts_all %in% names(TISSUES)])
# QC exclusions (sex check, foreign-tissue carryover)
excl <- fread("results/bulk_rnaseq/excluded_libraries.tsv", sep = "\t", data.table = FALSE)$sample
cat(sprintf("excluded (excluded_libraries.tsv): %s\n", paste(intersect(excl, colnames(cts)), collapse = ", ")))
cts <- cts[, !colnames(cts) %in% excl]
annot <- fread(IN_ANNOT, sep = "\t", data.table = FALSE)
stopifnot(identical(annot$gene_id, rownames(cts)))

parts <- do.call(rbind, strsplit(colnames(cts), "_"))
coldata <- data.frame(Tissue = parts[, 1], Sex = parts[, 2], Group = parts[, 3], Time = parts[, 4],
                      row.names = colnames(cts))
coldata$Tissue <- factor(coldata$Tissue, levels = names(TISSUES))
coldata$Sex    <- relevel(factor(coldata$Sex), ref = "M")
coldata$Group  <- relevel(factor(coldata$Group), ref = "Sed")
coldata$Time   <- relevel(factor(coldata$Time), ref = "ZT16")
print(table(coldata$Tissue))
stopifnot(all(table(coldata$Tissue) >= 22))   # 24 per tissue, minus QC exclusions

keep <- rowSums(cts) >= 5
cts <- cts[keep, ]
annot <- annot[keep, ]
is_smorf <- annot$gene_type == "smORF"
cat(sprintf("rows kept (rowSums >= 5): %d of %d (%d GENCODE, %d smORF)\n",
            sum(keep), length(keep), sum(!is_smorf), sum(is_smorf)))

# --- fit ---------------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(cts, coldata, design = ~ Sex + Group + Time + Tissue)
dds <- estimateSizeFactors(dds, type = "poscounts", controlGenes = which(!is_smorf))
print(summary(sizeFactors(dds)))
dds <- DESeq(dds, fitType = "local", parallel = TRUE)
saveRDS(dds, file.path(OUT, "tissues_dds.rds"))

# --- contrasts on the tissue effects (reference level Heart has effect 0) ----------------
coef_names <- resultsNames(dds)
print(coef_names)
tis_coef <- setNames(c(NA, paste0("Tissue_", names(TISSUES)[-1], "_vs_Heart")), names(TISSUES))
stopifnot(all(tis_coef[-1] %in% coef_names))
effect <- function(t) {                       # contrast vector giving tissue t's effect
  v <- setNames(rep(0, length(coef_names)), coef_names)
  if (!is.na(tis_coef[t])) v[tis_coef[t]] <- 1
  v
}
res_list <- list()
for (t in names(TISSUES)) {
  others <- setdiff(names(TISSUES), t)
  v <- effect(t) - Reduce(`+`, lapply(others, effect)) / length(others)
  res_list[[sprintf("%s_vs_rest", t)]] <- results(dds, contrast = v, parallel = TRUE)
}
# one group per Ribo-seq tissue: the adipose depots pooled (the adipose Ribo-seq runs are
# pooled) and the three brain regions pooled; a group's effect is the mean of its tissues'
# effects, and each group is tested against the mean of the other groups
GROUPS5 <- list(Heart = "Heart", Quad = "Quad", Liver = "Liver", Brain = c("Cortex", "Cerebel", "Hypothal"),
                Kidney = "Kid", Lung = "Lung", Adipose = c("BrownAdip", "inguinWAT", "epididWAT"))
geffect <- function(g) Reduce(`+`, lapply(GROUPS5[[g]], effect)) / length(GROUPS5[[g]])
# No Cook's filtering on the group contrasts (one adipose library was dropping
# canonical brain genes; with 3 libraries per design cell outliers can't be replaced), and a shrunken LFC
# for ranking, since unshrunk LFCs reach 30. lfcShrink(type = "normal") refits an expanded design whose
# coefficients don't match these numeric contrasts, and ashr/apeglm aren't in the env, so the same normal-prior
# shrinkage is applied to each contrast: prior SD from the 95th percentile of |LFC| (as DESeq2's
# estimateBetaPriorVar does with its upper quantile), shrunk LFC = LFC * prior_var / (prior_var + lfcSE^2)
shrink_normal <- function(r) {
  ok <- !is.na(r$log2FoldChange) & r$baseMean > 0
  pv <- (quantile(abs(r$log2FoldChange[ok]), 0.95) / qnorm(0.975))^2
  r$log2FoldChange * pv / (pv + r$lfcSE^2)
}
shrunk <- list()
for (g in names(GROUPS5)) {
  others <- setdiff(names(GROUPS5), g)
  v <- geffect(g) - Reduce(`+`, lapply(others, geffect)) / length(others)
  nm <- sprintf("%s_vs_restgroups", g)
  res_list[[nm]] <- results(dds, contrast = v, cooksCutoff = FALSE, parallel = TRUE)
  shrunk[[nm]] <- shrink_normal(res_list[[nm]])
}
for (i in seq_along(TISSUES)) for (j in seq_along(TISSUES)) if (i < j) {
  a <- names(TISSUES)[i]; b <- names(TISSUES)[j]
  res_list[[sprintf("%s_vs_%s", a, b)]] <- results(dds, contrast = effect(a) - effect(b), parallel = TRUE)
}

# sanity: one-vs-rest LFC tracks the raw log2 ratio of tissue mean / mean of the others' means
nc <- counts(dds, normalized = TRUE)
tmean <- sapply(names(TISSUES), function(t) rowMeans(nc[, coldata$Tissue == t]))
for (t in names(TISSUES)) {
  r <- res_list[[sprintf("%s_vs_rest", t)]]
  raw <- log2(tmean[, t] + 0.5) - rowMeans(log2(tmean[, setdiff(names(TISSUES), t)] + 0.5))
  hi <- r$baseMean > 100
  rho <- cor(r$log2FoldChange[hi], raw[hi])
  cat(sprintf("%-10s vs rest: cor(LFC, raw log2 ratio | baseMean > 100) = %.3f\n", t, rho))
  stopifnot(rho > 0.95)
}

# --- write -------------------------------------------------------------------------------
res_long <- rbindlist(lapply(names(res_list), function(nm) {
  r <- res_list[[nm]]
  data.table(gene_id = rownames(r), contrast = nm, baseMean = r$baseMean,
             log2FoldChange = r$log2FoldChange, lfcSE = r$lfcSE,
             pvalue = r$pvalue, padj = r$padj,
             log2FoldChange_shrunk = if (is.null(shrunk[[nm]])) NA_real_ else shrunk[[nm]])
}))
fwrite(res_long, file.path(OUT, "results.tsv.gz"), sep = "\t")
fwrite(data.table(gene_id = rownames(tmean), round(tmean, 3)), file.path(OUT, "tissue_mean_normalized.tsv.gz"),
       sep = "\t")
fwrite(data.table(sample = colnames(dds), coldata, size_factor = sizeFactors(dds)),
       file.path(OUT, "samples.tsv"), sep = "\t")

cat("\nUnreviewed smORFs Comprehensive in the matched Ribo-seq tissue, vs rest padj < 0.05 & LFC >= 1:\n")
for (t in names(TISSUES)) {
  r <- res_list[[sprintf("%s_vs_rest", t)]]
  tok <- lapply(strsplit(annot$comprehensive_in, "[,;| ]+"), function(x) x[x != ""])
  m <- is_smorf & vapply(tok, function(x) TISSUES[t] %in% x, logical(1))
  up <- !is.na(r$padj) & r$padj < 0.05 & r$log2FoldChange >= 1
  cat(sprintf("  %-10s %-6s rows %5d  up %5d\n", t, TISSUES[t], sum(m), sum(up & m)))
}

# --- PCA: 2,000 most variable GENCODE genes ----------------------------------------------
vsd <- vst(dds, blind = FALSE)
gx <- assay(vsd)[!is_smorf, ]
top <- head(order(apply(gx, 1, var), decreasing = TRUE), N_PCA)
pca <- prcomp(t(gx[top, ]), center = TRUE, scale. = FALSE)
var_exp <- pca$sdev^2 / sum(pca$sdev^2)
fwrite(data.table(sample = rownames(pca$x), coldata[rownames(pca$x), ], pca$x[, 1:5]),
       file.path(OUT, "pca_scores.tsv"), sep = "\t")
fwrite(data.table(pc = paste0("PC", seq_along(var_exp)), var_explained = var_exp, n_rows = length(top)),
       file.path(OUT, "pca_var.tsv"), sep = "\t")
cat(sprintf("PC1 %.1f%%, PC2 %.1f%%\n", 100 * var_exp[1], 100 * var_exp[2]))
