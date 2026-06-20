#!/usr/bin/env bash
# Re-run per-stratum + interaction cis-QTL with the SENSITIVITY covariate file
# (which includes cytogenetic subtype one-hots in addition to the primary set).
# Outputs land in a parallel results tree so primary results are preserved.
#
# Outputs:
#   results/08_sensitivity/perstratum/<S>/<expr|psi>/...
#   results/08_sensitivity/interaction/<expr|psi>...

SCRIPT_NAME="08a_run_sensitivity_models"
source "${PROJ_DIR:?set PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_cmd "${PYTHON}"
"${PYTHON}" -c "import tensorqtl" 2>/dev/null || die "tensorqtl not installed"

STATUS="${RESULTS_DIR}/01_harmonize/stratum_status.tsv"
GLOBAL_VCF="${RESULTS_DIR}/01_harmonize/genotypes.qc.vcf.gz"
EXPR_BED="${RESULTS_DIR}/05_phenotypes/expression.bed.gz"
PSI_BED="${RESULTS_DIR}/05_phenotypes/psi.bed.gz"
COV_EXPR_S="${RESULTS_DIR}/03_covariates/covariates_sensitivity_expr.tsv"
COV_PSI_S="${RESULTS_DIR}/03_covariates/covariates_sensitivity_psi.tsv"

OUT_BASE="${RESULTS_DIR}/08_sensitivity"
mkout "${OUT_BASE}/perstratum" "${OUT_BASE}/interaction"

# --- per-stratum sensitivity ---
run_stratum() {
    local s="$1" pheno_bed="$2" cov_file="$3" label="$4"
    [[ -s "${pheno_bed}" && -s "${cov_file}" ]] || return
    local samp_list="${RESULTS_DIR}/01_harmonize/sites_by_stratum/${s}.samples.txt"
    [[ -s "${samp_list}" ]] || return
    local out_dir="${OUT_BASE}/perstratum/${s}/${label}"; mkout "${out_dir}"
    local sub_vcf="${out_dir}/genotypes.vcf.gz"
    "${BCFTOOLS}" view --threads "${THREADS}" -S "${samp_list}" --force-samples \
        "${GLOBAL_VCF}" -Oz -o "${sub_vcf}"
    "${TABIX}" -f -p vcf "${sub_vcf}"
    "${PYTHON}" -m tensorqtl "${sub_vcf}" "${pheno_bed}" "${out_dir}/${label}" \
        --covariates "${cov_file}" --window "${CIS_WINDOW_BP}" --mode cis_nominal
}

awk -F'\t' 'NR>1 && $3=="ok" {print $1}' "${STATUS}" | while read -r s; do
    log "sensitivity stratum=${s}"
    run_stratum "${s}" "${EXPR_BED}" "${COV_EXPR_S}" "expr"
    run_stratum "${s}" "${PSI_BED}"  "${COV_PSI_S}"  "psi"
done

# --- interaction sensitivity (re-uses the stratum interaction matrix built in 06b) ---
INT_MAT="${RESULTS_DIR}/06_qtl/interaction/stratum_interaction.tsv"
require_file "${INT_MAT}"
for combo in "expr:${EXPR_BED}:${COV_EXPR_S}" "psi:${PSI_BED}:${COV_PSI_S}"; do
    IFS=':' read -r lbl bed cov <<< "${combo}"
    [[ -s "${bed}" ]] || continue
    out="${OUT_BASE}/interaction/${lbl}"
    "${PYTHON}" -m tensorqtl "${GLOBAL_VCF}" "${bed}" "${out}" \
        --covariates "${cov}" --interaction "${INT_MAT}" \
        --window "${CIS_WINDOW_BP}" --best_only --mode cis_nominal
done

log "stage 8a complete"
