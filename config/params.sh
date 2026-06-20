# Central pipeline parameters. Source from every script (shell or R via Sys.getenv).
# Nextflow will read the same file via params.config or env injection.

# ---- Project paths ----
export PROJ_DIR="${PROJ_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
export RESULTS_DIR="${PROJ_DIR}/results"
export LOG_DIR="${PROJ_DIR}/logs"
export SCRIPT_DIR="${PROJ_DIR}/scripts"
export BIN_DIR="${PROJ_DIR}/bin"
export CONFIG_DIR="${PROJ_DIR}/config"

# ---- Inputs (set per-cohort) ----
export INPUT_VCF="${INPUT_VCF:-/path/to/imputed.vcf.gz}"
export INPUT_COUNTS="${INPUT_COUNTS:-/path/to/featurecounts_matrix.tsv}"
export INPUT_SPLADDER_DIR="${INPUT_SPLADDER_DIR:-/path/to/spladder_out}"
export INPUT_RFMIX_MSP="${INPUT_RFMIX_MSP:-/path/to/rfmix.msp.tsv}"
export INPUT_GRAFANC_TSV="${INPUT_GRAFANC_TSV:-/path/to/grafanc.tsv}"
export GENE_GTF="${GENE_GTF:-/path/to/gencode.v44.annotation.gtf.gz}"

export SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${CONFIG_DIR}/samples.tsv}"

# ---- Genotype QC thresholds ----
export MAF_GLOBAL="${MAF_GLOBAL:-0.01}"
export MAF_STRATUM="${MAF_STRATUM:-0.05}"
export IMPUTE_R2_MIN="${IMPUTE_R2_MIN:-0.8}"
export HWE_P_MIN="${HWE_P_MIN:-1e-6}"
export MISSING_MAX="${MISSING_MAX:-0.05}"

# ---- Expression normalization ----
export EXPR_TPM_MIN="${EXPR_TPM_MIN:-0.1}"
export EXPR_COUNT_MIN="${EXPR_COUNT_MIN:-6}"
export EXPR_FRAC_SAMPLES="${EXPR_FRAC_SAMPLES:-0.20}"

# ---- sQTL / PSI ----
export PSI_MIN_SAMPLES="${PSI_MIN_SAMPLES:-10}"
export PSI_MIN_VARIANCE="${PSI_MIN_VARIANCE:-0.005}"

# ---- Covariates ----
# GrafAnc continuous coords used in place of genotype PCs
export ANCESTRY_COORDS="GD1,GD2,GD3"
# Known biological/technical covariates pulled from sample manifest
export KNOWN_COVARIATES="sex,age,blast_pct,dx_status,batch"
# Cytogenetic subtype: excluded from primary model, included only in sensitivity
export SUBTYPE_COL="cyto_subtype"
# PCAforQTL: BE = Buja-Eyuboglu permutation test; max PCs to consider
export PCAFORQTL_MAX_K="${PCAFORQTL_MAX_K:-50}"

# ---- Tractor (ancestry-deconvoluted dosage) thresholds ----
# Minimum admixed-sample N to attempt Tractor-encoded per-ancestry QTL.
# 2-way (e.g. AFR-EUR African American subset) is the primary head-to-head vs LAMatrix.
# 3-way (e.g. AFR-EUR-AMR) is more demanding because each per-ancestry term
# gets a slice of the dosage; lowered to 75 per user instruction.
export TRACTOR_MIN_N_2WAY="${TRACTOR_MIN_N_2WAY:-100}"
export TRACTOR_MIN_N_3WAY="${TRACTOR_MIN_N_3WAY:-75}"

# ---- cis window for QTL ----
export CIS_WINDOW_BP="${CIS_WINDOW_BP:-1000000}"

# ---- Suggestive p-value threshold (used downstream for fine-mapping triggers
# and sensitivity-comparison filtering) ----
export SUGGESTIVE_P="${SUGGESTIVE_P:-1e-5}"

# ---- Fine-mapping (SuSiE / MESuSiE) ----
export SUSIE_L_MAX="${SUSIE_L_MAX:-10}"
export SUSIE_COVERAGE="${SUSIE_COVERAGE:-0.95}"
export MESUSIE_L_MAX="${MESUSIE_L_MAX:-10}"
export MESUSIE_COVERAGE="${MESUSIE_COVERAGE:-0.95}"

# ---- Ancestry strata ----
# GrafAnc continental codes (first digit of AncGroupID):
#   100 AFR  200 MEN  300 EUR  400 SAS  500 EAS  600 AMR  700 OCN  800 MIX
# Sample manifest column `grafanc_group` should hold these 3-letter labels.
export STRATA="AFR,MEN,EUR,SAS,EAS,AMR,OCN,MIX"

# Pooling map for under-powered strata; format: "DEST<-SRC1+SRC2,..."
# Example: pool Latin1 + Latin2 stays under AMR by default since AncGroupID
# already collapses them. Add cross-continental pools here ONLY if you accept
# the genetic-distance cost (do NOT pool SAS+EAS by default).
export STRATUM_POOLING="${STRATUM_POOLING:-}"

# Minimum samples required to run a stratified QTL scan.
# Below this, the stratum is excluded from per-stratum runs but kept in the
# pooled cross-ancestry analysis.
export MIN_N_PER_STRATUM="${MIN_N_PER_STRATUM:-40}"

# Hard floor — strata with N below this are relabeled as "OTHER" and pooled
# together for the cross-ancestry run (they're too small to estimate
# stratum-specific GD effects reliably on their own, but we keep the samples).
export MIN_N_HARD_FLOOR="${MIN_N_HARD_FLOOR:-15}"

# ---- Tool binaries (override if not on PATH) ----
export BCFTOOLS="${BCFTOOLS:-bcftools}"
export PLINK2="${PLINK2:-plink2}"
export TABIX="${TABIX:-tabix}"
export RSCRIPT="${RSCRIPT:-Rscript}"
export PYTHON="${PYTHON:-python3}"

# ---- Threads ----
export THREADS="${THREADS:-8}"
