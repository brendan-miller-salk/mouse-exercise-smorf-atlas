"""Where every script finds its files: this repository's folders (the layout table below) and the things
outside it. Scripts import this module; they find it by walking up from their own folder.

Only the references, the ORF-calling workflow and the raw data sit outside the repository. Set these
environment variables when the defaults do not match your machine:

  RIBOSEQ_REFS      reference directory: GRCm39.primary_assembly.genome.fa (+ .fai), ensembl110.GRCm39.chr.gtf,
                    ensembl110.GRCm39.cdna.fa, gencode.vM33.primary_assembly.annotation.gtf.gz, uniprot_*/ and
                    ensembl110_conservation/ (built by the workflow's refs/fetch_references.sh).
                    Default: ../pipelines/riboseq/refs next to this repository. Only the genome-reading steps need it.
  ORF_WORKFLOW_DIR  the ORF-calling and translation-signature scoring workflow (the Zenodo code record, unzipped).
                    Only the QC scripts import from it; no figure needs it. Default: ../pipelines/orf-workflow.
  SITE_DATA         the folder holding the raw data (bulk RNA-seq BAMs in bulk_transcriptome/aligned_bam, the
                    quadriceps Ribo-seq FASTQs). Default: the parent of this repository.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent       # this file is code/repo_paths.py
SITE = Path(os.environ.get("SITE_DATA", ROOT.parent))
REFS = Path(os.environ.get("RIBOSEQ_REFS", SITE / "pipelines" / "riboseq" / "refs"))
ORF_WORKFLOW_DIR = Path(os.environ.get("ORF_WORKFLOW_DIR", SITE / "pipelines" / "orf-workflow"))
ORF_WORKFLOW_SCRIPTS = ORF_WORKFLOW_DIR / "workflow" / "scripts"

# --- the repository's layout --------------------------------------------------------------------------------
CODE, RESULTS, CONFIG = ROOT / "code", ROOT / "results", ROOT / "config"
CATALOG = RESULTS / "catalog"                       # the combined smORF catalog (orfs.csv, pan_id_keys.tsv, ...)
BULK = RESULTS / "bulk_rnaseq"                     # bulk RNA-seq counts and DESeq2 results
LOCALIZATION = RESULTS / "localization"            # DeepLoc 2.1 and UniProt subcellular locations
CONSERVATION = RESULTS / "conservation"            # DIAMOND start-Met check and ORBL scores
NOVEL_DB = RESULTS / "novel_smorf_db"              # the Unreviewed smORF database
SUPP_TABLES = RESULTS / "supplementary_tables"     # Tables S1-S6 as built
TABLE_INPUTS = SUPP_TABLES / "inputs"              # inputs of Tables S2-S3 made on the cluster by code/tables/ checks
SCRIPTS = CODE / "analysis"                        # the analysis scripts (importable: smorf_cartoons, tau, ...)
TABLES = CODE / "tables"                           # the Tables S1-S6 builder and the checks
TYPOGRAPHY = CODE / "figures"                      # cell_typography.py
ATLAS = CODE / "atlas"                             # the Streamlit app, its build and its data
DATASETS = CONFIG / "datasets.tsv"                 # the Ribo-seq libraries, used or excluded
RUNS = {"heart": "heart", "muscle": "muscle", "liver": "liver", "brain": "brain", "kidney": "kidney",
        "lung": "lung", "bat": "adipose/bat", "beige": "adipose/beige", "wat": "adipose/wat"}   # run tag -> folder


def run_dir(run):
    """A Ribo-seq run's configuration (config.yaml, samples.tsv); `run` is a tag of RUNS or its folder."""
    return CONFIG / "riboseq_runs" / RUNS.get(run, run)


def run_results(run):
    """A Ribo-seq run's outputs (summary.csv, scoring/; orfs.csv and annotations/ from the data bundle)."""
    return RESULTS / "riboseq_runs" / RUNS.get(run, run)


def fig_script(fig):
    """The drawing script of a figure, e.g. fig_script('figure2')."""
    return CODE / "figures" / f"{fig}.py"


def fig_dir(fig):
    """Where a figure's outputs go (pdf, png, legend, statistics), e.g. fig_dir('figureS6')."""
    return RESULTS / "figures" / fig


def fig_data(fig):
    """A figure's derived inputs and caches."""
    return fig_dir(fig) / "data"


GENOME = REFS / "GRCm39.primary_assembly.genome.fa"
GENOME_FAI = REFS / "GRCm39.primary_assembly.genome.fa.fai"
ENSEMBL_GTF = REFS / "ensembl110.GRCm39.chr.gtf"
NOVEL_GTF = RESULTS / "novel_transcripts" / "ms_stringtie_novel.gtf"   # the StringTie assembly (data bundle: novel_transcripts)
GENCODE_GTF = REFS / "gencode.vM33.primary_assembly.annotation.gtf.gz"
BULK_BAM_DIR = SITE / "bulk_transcriptome" / "aligned_bam"
