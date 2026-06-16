#!/usr/bin/env bash
# Build tensorQTL-format phenotype BED for cis-sQTL from SplAdder PSI matrix.
# Format: #chr  start  end  event_id  sample1  ...
# Position = event midpoint (SplAdder reports event coordinates per row).
#
# Inputs : results/02_normalize/psi.inv_norm.tsv
#          results/02_normalize/psi.event_map.tsv
# Output : results/05_phenotypes/psi.bed.gz (+ .tbi)

SCRIPT_NAME="05b_make_psi_bed"
source "${PROJ_DIR:?set PROJ_DIR before running}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_cmd "${RSCRIPT}"
require_cmd "${TABIX}"

OUT="${RESULTS_DIR}/05_phenotypes"
mkout "${OUT}"

"${RSCRIPT}" - \
  "${RESULTS_DIR}/02_normalize/psi.inv_norm.tsv" \
  "${RESULTS_DIR}/02_normalize/psi.event_map.tsv" \
  "${OUT}/psi.bed" <<'EOF'
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
psi  <- fread(args[1])
meta <- fread(args[2])
chrom_col <- intersect(c("contig","chrom","seqnames"), names(meta))[1]
m <- merge(meta[, .(event_id, chrom = get(chrom_col), start, end)],
           psi, by = "event_id")
m[, mid_start := as.integer((start + end) %/% 2L) - 1L]
m[, mid_end   := mid_start + 1L]
m <- m[order(chrom, mid_start)]
sample_cols <- setdiff(names(psi), "event_id")
bed <- data.table(
  `#chr` = as.character(m$chrom),
  start  = m$mid_start,
  end    = m$mid_end,
  event_id = m$event_id
)
bed <- cbind(bed, m[, sample_cols, with = FALSE])
fwrite(bed, args[3], sep = "\t")
EOF

bgzip -f "${OUT}/psi.bed"
"${TABIX}" -f -p bed "${OUT}/psi.bed.gz"
log "wrote ${OUT}/psi.bed.gz"
