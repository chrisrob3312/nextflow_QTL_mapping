#!/usr/bin/env bash
# Stage 1 orchestrator: harmonization + normalization + covariates + LA prep + phenotype BEDs.
# Each step is idempotent; rerun the whole thing or `bash scripts/<NN>_*.sh` individually.
#
# Usage:
#   PROJ_DIR=$(pwd) bash run_qc.sh
#   PROJ_DIR=$(pwd) STEPS="01b 02a 03a" bash run_qc.sh   # subset

set -euo pipefail
export PROJ_DIR="${PROJ_DIR:-$(cd "$(dirname "$0")" && pwd)}"
source "${PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"

mkout "${LOG_DIR}"; mkout "${RESULTS_DIR}"

ALL_STEPS=(
  "01a:scripts/01_harmonize/01a_sample_match.sh"
  "01b:scripts/01_harmonize/01b_filter_variants.sh"
  "02a:scripts/02_normalize/02a_normalize_expression.R"
  "02b:scripts/02_normalize/02b_normalize_psi.R"
  "03a:scripts/03_covariates/03a_select_pcs.R"
  "03b:scripts/03_covariates/03b_assemble_covariates.R"
  "04a:scripts/04_local_ancestry/04a_msp_to_la_matrix.py"
  "05a:scripts/05_phenotypes/05a_make_expression_bed.sh"
  "05b:scripts/05_phenotypes/05b_make_psi_bed.sh"
)

WANT="${STEPS:-}"
for entry in "${ALL_STEPS[@]}"; do
    tag="${entry%%:*}"; rel="${entry#*:}"; abs="${PROJ_DIR}/${rel}"
    if [[ -n "${WANT}" && ! " ${WANT} " =~ " ${tag} " ]]; then continue; fi
    [[ -x "${abs}" || "${abs}" == *.R || "${abs}" == *.py ]] || chmod +x "${abs}"
    log "==> ${tag}: ${rel}"
    case "${abs}" in
        *.sh) bash "${abs}" ;;
        *.R)  "${RSCRIPT}" "${abs}" ;;
        *.py)
            "${PYTHON}" "${abs}" \
                --vcf "${RESULTS_DIR}/01_harmonize/genotypes.qc.vcf.gz" \
                --msp "${INPUT_RFMIX_MSP}" \
                --out "${RESULTS_DIR}/04_local_ancestry/la_dosage.h5" \
                --ancestry-labels "${ANCESTRY_LABELS:-AFR,EUR,AMR}"
            ;;
    esac
done

log "stage 1 complete"
