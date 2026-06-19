#!/usr/bin/env bash
# Pooled cross-ancestry cis-QTL with stratum interaction.
# Fits per variant-phenotype pair:
#   pheno ~ G + G:stratum + stratum + covariates
# tensorQTL --interaction expects a per-sample interaction matrix; we feed it
# a one-hot stratum encoding (n_samples x n_strata-1, dropping OTHER as ref).
# Reports interaction p per stratum (effect heterogeneity) plus the main G effect.
#
# Output:
#   results/06_qtl/interaction/<expr|psi>.cis_qtl_top_assoc.txt.gz
#   results/06_qtl/interaction/<expr|psi>.cis_qtl_pairs.<chr>.parquet

SCRIPT_NAME="06b_tensorqtl_cis_interaction"
source "${PROJ_DIR:?set PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_cmd "${PYTHON}"
"${PYTHON}" -c "import tensorqtl" 2>/dev/null || die "tensorqtl not installed"

GLOBAL_VCF="${RESULTS_DIR}/01_harmonize/genotypes.qc.vcf.gz"
EXPR_BED="${RESULTS_DIR}/05_phenotypes/expression.bed.gz"
PSI_BED="${RESULTS_DIR}/05_phenotypes/psi.bed.gz"
COV_EXPR="${RESULTS_DIR}/03_covariates/covariates_primary_expr.tsv"
COV_PSI="${RESULTS_DIR}/03_covariates/covariates_primary_psi.tsv"

OUT="${RESULTS_DIR}/06_qtl/interaction"; mkout "${OUT}"

# Build stratum interaction matrix (one-hot, OTHER as ref). One row per sample,
# columns = stratum indicators. Samples missing from sample_kept are dropped.
"${RSCRIPT}" - "${SAMPLE_MANIFEST}" "${RESULTS_DIR}/01_harmonize/samples_kept.txt" \
              "${RESULTS_DIR}/01_harmonize/stratum_status.tsv" \
              "${OUT}/stratum_interaction.tsv" <<'EOF'
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
m    <- fread(args[1])
keep <- readLines(args[2])
stat <- fread(args[3])
m <- m[sample_id %in% keep]

pool <- stat[status == "pooled_to_OTHER", stratum]
m[grafanc_group %in% pool, grafanc_group := "OTHER"]
m[is.na(grafanc_group) | grafanc_group == "", grafanc_group := "OTHER"]

m[, grafanc_group := factor(grafanc_group, levels = unique(c("OTHER", sort(unique(grafanc_group)))))]
mm <- model.matrix(~ grafanc_group - 1, data = m)[, -1, drop = FALSE]
colnames(mm) <- sub("^grafanc_group", "stratum_", colnames(mm))
out <- data.table(sample_id = m$sample_id, mm)
fwrite(out, args[4], sep = "\t")
EOF

run_pheno() {
    local pheno_bed="$1" cov_file="$2" label="$3"
    [[ -s "${pheno_bed}" ]] || { warn "missing ${pheno_bed}; skipping ${label}"; return; }
    "${PYTHON}" -m tensorqtl "${GLOBAL_VCF}" "${pheno_bed}" "${OUT}/${label}" \
        --covariates "${cov_file}" \
        --interaction "${OUT}/stratum_interaction.tsv" \
        --window "${CIS_WINDOW_BP}" \
        --best_only \
        --mode cis_nominal
}

run_pheno "${EXPR_BED}" "${COV_EXPR}" "expr"
run_pheno "${PSI_BED}"  "${COV_PSI}"  "psi"

log "stage 6b complete"
