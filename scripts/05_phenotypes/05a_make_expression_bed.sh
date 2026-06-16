#!/usr/bin/env bash
# Build tensorQTL-format phenotype BED for cis-eQTL.
# Format: #chr  start  end  gene_id  sample1  sample2  ...
# Position = TSS (start of gene on + strand, end on - strand) for cis-window anchoring.
#
# Inputs : results/02_normalize/expression.inv_norm.tsv
#          ${GENE_GTF}
# Output : results/05_phenotypes/expression.bed.gz (+ .tbi)

SCRIPT_NAME="05a_make_expression_bed"
source "${PROJ_DIR:?set PROJ_DIR before running}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_file "${GENE_GTF}"
require_cmd "${RSCRIPT}"
require_cmd "${TABIX}"

OUT="${RESULTS_DIR}/05_phenotypes"
mkout "${OUT}"

"${RSCRIPT}" - "${RESULTS_DIR}/02_normalize/expression.inv_norm.tsv" "${GENE_GTF}" "${OUT}/expression.bed" <<'EOF'
suppressPackageStartupMessages({ library(data.table); library(rtracklayer) })
args <- commandArgs(trailingOnly = TRUE)
expr <- fread(args[1])
gtf  <- as.data.frame(rtracklayer::import(args[2], feature.type = "gene"))
gtf  <- gtf[, c("seqnames","start","end","strand","gene_id")]
gtf$tss <- ifelse(gtf$strand == "+", gtf$start, gtf$end)
gtf$gene_id_short <- sub("\\..*$", "", gtf$gene_id)
expr$gene_id_short <- sub("\\..*$", "", expr$gene_id)
m <- merge(gtf, expr, by = "gene_id_short")
m <- m[order(m$seqnames, m$tss), ]
sample_cols <- setdiff(names(expr), c("gene_id","gene_id_short"))
bed <- data.table(
  `#chr` = as.character(m$seqnames),
  start  = m$tss - 1L,
  end    = m$tss,
  gene_id = m$gene_id
)
bed <- cbind(bed, m[, sample_cols, with = FALSE])
fwrite(bed, args[3], sep = "\t")
EOF

bgzip -f "${OUT}/expression.bed"
"${TABIX}" -f -p bed "${OUT}/expression.bed.gz"
log "wrote ${OUT}/expression.bed.gz"
