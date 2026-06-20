#!/usr/bin/env bash
# Stage 3 orchestrator: sensitivity analysis + fine-mapping.
# Depends on stage 2 outputs in results/06_qtl/.
#
# Usage:
#   PROJ_DIR=$(pwd) bash run_finemap.sh
#   PROJ_DIR=$(pwd) STEPS="09a 09b" bash run_finemap.sh

set -euo pipefail
export PROJ_DIR="${PROJ_DIR:-$(cd "$(dirname "$0")" && pwd)}"
source "${PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"

mkout "${LOG_DIR}"; mkout "${RESULTS_DIR}"

ALL_STEPS=(
  "08a:scripts/08_sensitivity/08a_run_sensitivity_models.sh"
  "08b:scripts/08_sensitivity/08b_compare_primary_vs_sensitivity.R"
  "09a:scripts/09_finemap/09a_susie_perstratum.R"
  "09b:scripts/09_finemap/09b_mesusie.R"
)

WANT="${STEPS:-}"
for entry in "${ALL_STEPS[@]}"; do
    tag="${entry%%:*}"; rel="${entry#*:}"; abs="${PROJ_DIR}/${rel}"
    if [[ -n "${WANT}" && ! " ${WANT} " =~ " ${tag} " ]]; then continue; fi
    log "==> ${tag}: ${rel}"
    case "${abs}" in
        *.sh) bash "${abs}" ;;
        *.R)  "${RSCRIPT}" "${abs}" ;;
    esac
done

log "stage 3 complete"
