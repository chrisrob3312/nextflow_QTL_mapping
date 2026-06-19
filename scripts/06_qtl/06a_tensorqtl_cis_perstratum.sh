#!/usr/bin/env bash
# Per-stratum cis-eQTL and cis-sQTL via tensorQTL.
# Runs only for strata flagged 'ok' in results/01_harmonize/stratum_status.tsv
# (i.e. N >= MIN_N_PER_STRATUM). Smaller strata are handled by 06b
# (pooled cross-ancestry interaction model).
#
# Output (per stratum, per phenotype):
#   results/06_qtl/perstratum/<STRATUM>/<expr|psi>.cis_qtl.txt.gz      # gene-level top hit + empirical p
#   results/06_qtl/perstratum/<STRATUM>/<expr|psi>.cis_qtl_pairs.<chr>.parquet  # nominal pass

SCRIPT_NAME="06a_tensorqtl_cis_perstratum"
source "${PROJ_DIR:?set PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_cmd "${PYTHON}"
"${PYTHON}" -c "import tensorqtl" 2>/dev/null || die "tensorqtl not installed: pip install tensorqtl"

STATUS="${RESULTS_DIR}/01_harmonize/stratum_status.tsv"
require_file "${STATUS}"
GLOBAL_VCF="${RESULTS_DIR}/01_harmonize/genotypes.qc.vcf.gz"
require_file "${GLOBAL_VCF}"
EXPR_BED="${RESULTS_DIR}/05_phenotypes/expression.bed.gz"
PSI_BED="${RESULTS_DIR}/05_phenotypes/psi.bed.gz"
COV_EXPR="${RESULTS_DIR}/03_covariates/covariates_primary_expr.tsv"
COV_PSI="${RESULTS_DIR}/03_covariates/covariates_primary_psi.tsv"

OUT_BASE="${RESULTS_DIR}/06_qtl/perstratum"
mkout "${OUT_BASE}"

run_stratum() {
    local s="$1" pheno_bed="$2" cov_file="$3" label="$4"
    [[ -s "${pheno_bed}" ]] || { warn "missing ${pheno_bed}; skipping ${label}"; return; }
    [[ -s "${cov_file}"  ]] || { warn "missing ${cov_file};  skipping ${label}"; return; }
    local samp_list="${RESULTS_DIR}/01_harmonize/sites_by_stratum/${s}.samples.txt"
    require_file "${samp_list}"

    local out_dir="${OUT_BASE}/${s}/${label}"; mkout "${out_dir}"
    local sub_vcf="${out_dir}/genotypes.vcf.gz"
    "${BCFTOOLS}" view --threads "${THREADS}" -S "${samp_list}" --force-samples \
        "${GLOBAL_VCF}" -Oz -o "${sub_vcf}"
    "${TABIX}" -f -p vcf "${sub_vcf}"

    "${PYTHON}" -m tensorqtl "${sub_vcf}" "${pheno_bed}" "${out_dir}/${label}" \
        --covariates "${cov_file}" \
        --window "${CIS_WINDOW_BP}" \
        --mode cis
    "${PYTHON}" -m tensorqtl "${sub_vcf}" "${pheno_bed}" "${out_dir}/${label}" \
        --covariates "${cov_file}" \
        --window "${CIS_WINDOW_BP}" \
        --mode cis_nominal
}

awk -F'\t' 'NR>1 && $3=="ok" {print $1}' "${STATUS}" | while read -r s; do
    log "running stratum=${s}"
    run_stratum "${s}" "${EXPR_BED}" "${COV_EXPR}" "expr"
    run_stratum "${s}" "${PSI_BED}"  "${COV_PSI}"  "psi"
done

log "stage 6a complete"
