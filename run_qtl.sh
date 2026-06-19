#!/usr/bin/env bash
# Stage 2 orchestrator: QTL discovery + cross-ancestry meta.
# Depends on stage 1 outputs in results/{01_harmonize,03_covariates,04_local_ancestry,05_phenotypes}.
#
# Usage:
#   PROJ_DIR=$(pwd) bash run_qtl.sh
#   PROJ_DIR=$(pwd) STEPS="06b 06d" bash run_qtl.sh

set -euo pipefail
export PROJ_DIR="${PROJ_DIR:-$(cd "$(dirname "$0")" && pwd)}"
source "${PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"

mkout "${LOG_DIR}"; mkout "${RESULTS_DIR}"

ALL_STEPS=(
  "06a:scripts/06_qtl/06a_tensorqtl_cis_perstratum.sh"
  "06b:scripts/06_qtl/06b_tensorqtl_cis_interaction.sh"
  "06c:scripts/06_qtl/06c_lamatrix_afr_eur.R"
  "06d:scripts/06_qtl/06d_tractor_qtl.sh"
  "07a:scripts/07_meta/07a_mashr.R"
)

WANT="${STEPS:-}"
for entry in "${ALL_STEPS[@]}"; do
    tag="${entry%%:*}"; rel="${entry#*:}"; abs="${PROJ_DIR}/${rel}"
    if [[ -n "${WANT}" && ! " ${WANT} " =~ " ${tag} " ]]; then continue; fi
    log "==> ${tag}: ${rel}"
    case "${abs}" in
        *.sh) bash "${abs}" ;;
        *.R)  "${RSCRIPT}" "${abs}" ;;
        *.py) "${PYTHON}"  "${abs}" ;;
    esac
done

log "stage 2 complete"
