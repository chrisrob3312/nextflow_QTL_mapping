#!/usr/bin/env bash
# Driver for Tractor-encoded cis-eQTL/sQTL.
# Runs 2-way (AFR-EUR) and, if enough admixed samples, 3-way (AFR-EUR-AMR).

SCRIPT_NAME="06d_tractor_qtl"
source "${PROJ_DIR:?set PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

LA_H5="${RESULTS_DIR}/04_local_ancestry/la_dosage.h5"
require_file "${LA_H5}"

OUT_BASE="${RESULTS_DIR}/06_qtl/tractor"; mkout "${OUT_BASE}"

# Build admixed sample lists from the manifest. "Admixed" here = samples where
# at least one haplotype carries the minor target ancestry. We approximate via
# the manifest's grafanc_group: MIX, AFR, EUR, AMR all eligible for inclusion;
# stricter LA-tract-based inclusion can be enforced later via --include.
"${RSCRIPT}" - "${SAMPLE_MANIFEST}" \
    "${RESULTS_DIR}/01_harmonize/samples_kept.txt" \
    "${OUT_BASE}/include_2way.txt" "${OUT_BASE}/include_3way.txt" <<'EOF'
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
m    <- fread(args[1])
keep <- readLines(args[2])
m    <- m[sample_id %in% keep]
writeLines(m[grafanc_group %in% c("AFR","EUR","MIX"), sample_id], args[3])
writeLines(m[grafanc_group %in% c("AFR","EUR","AMR","MIX"), sample_id], args[4])
EOF

N2=$(wc -l < "${OUT_BASE}/include_2way.txt")
N3=$(wc -l < "${OUT_BASE}/include_3way.txt")
log "2-way candidate N=${N2}; 3-way candidate N=${N3}"

run_tractor() {
    local mode="$1" inc="$2" min_n="$3"
    local n; n=$(wc -l < "${inc}")
    if (( n < min_n )); then
        warn "skipping ${mode}: N=${n} < ${min_n}"; return
    fi
    local out_dir="${OUT_BASE}/${mode}"; mkout "${out_dir}"
    "${PYTHON}" "${SCRIPT_DIR}/06_qtl/06d_tractor_qtl.py" \
        --la-h5 "${LA_H5}" \
        --pheno-bed "${RESULTS_DIR}/05_phenotypes/expression.bed.gz" \
        --cov "${RESULTS_DIR}/03_covariates/covariates_primary_expr.tsv" \
        --include "${inc}" --cis-window "${CIS_WINDOW_BP}" \
        --mode "${mode}" --out "${out_dir}/expr.tractor.cis.tsv.gz"
    if [[ -s "${RESULTS_DIR}/05_phenotypes/psi.bed.gz" ]]; then
        "${PYTHON}" "${SCRIPT_DIR}/06_qtl/06d_tractor_qtl.py" \
            --la-h5 "${LA_H5}" \
            --pheno-bed "${RESULTS_DIR}/05_phenotypes/psi.bed.gz" \
            --cov "${RESULTS_DIR}/03_covariates/covariates_primary_psi.tsv" \
            --include "${inc}" --cis-window "${CIS_WINDOW_BP}" \
            --mode "${mode}" --out "${out_dir}/psi.tractor.cis.tsv.gz"
    fi
}

run_tractor 2way "${OUT_BASE}/include_2way.txt" "${TRACTOR_MIN_N_2WAY}"
run_tractor 3way "${OUT_BASE}/include_3way.txt" "${TRACTOR_MIN_N_3WAY}"

log "stage 6d complete"
