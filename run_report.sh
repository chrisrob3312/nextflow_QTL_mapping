#!/usr/bin/env bash
# QC report card + coloc + visualization orchestrator.
# Run after stages 1-3 (or just stage 1 for the QC report card alone).
#
# Usage:
#   PROJ_DIR=$(pwd) bash run_report.sh                  # all
#   PROJ_DIR=$(pwd) STEPS="00b" bash run_report.sh      # QC report only
#   PROJ_DIR=$(pwd) STEPS="10a 11a" bash run_report.sh  # coloc + Manhattan
#
# Coloc requires a filled-in GWAS manifest at config/gwas_sumstats.tsv
# (copy from template). Coloc steps no-op if the manifest is missing.

set -euo pipefail
export PROJ_DIR="${PROJ_DIR:-$(cd "$(dirname "$0")" && pwd)}"
source "${PROJ_DIR}/config/params.sh"
source "${BIN_DIR}/common.sh"

export GWAS_SUMSTATS_MANIFEST="${GWAS_SUMSTATS_MANIFEST:-${CONFIG_DIR}/gwas_sumstats.tsv}"
export COLOC_PP4_MIN="${COLOC_PP4_MIN:-0.8}"
export LOCUSZOOM_TOP_N="${LOCUSZOOM_TOP_N:-20}"

mkout "${LOG_DIR}"; mkout "${RESULTS_DIR}"

ALL_STEPS=(
  "00b:scripts/00_qc_report/00b_sample_qc_report.R"
  "10a:scripts/10_coloc/10a_coloc_abf.R"
  "10b:scripts/10_coloc/10b_coloc_susie.R"
  "11a:scripts/11_viz/11a_manhattan_plots.R"
  "11b:scripts/11_viz/11b_delta_beta_scatter.R"
  "11c:scripts/11_viz/11c_locuszoom.R"
)

WANT="${STEPS:-}"
for entry in "${ALL_STEPS[@]}"; do
    tag="${entry%%:*}"; rel="${entry#*:}"; abs="${PROJ_DIR}/${rel}"
    if [[ -n "${WANT}" && ! " ${WANT} " =~ " ${tag} " ]]; then continue; fi
    log "==> ${tag}: ${rel}"
    "${RSCRIPT}" "${abs}"
done

log "report stage complete"
