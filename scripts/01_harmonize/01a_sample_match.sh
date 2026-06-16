#!/usr/bin/env bash
# Reconcile sample IDs between VCF, counts matrix, and manifest.
# Output: results/01_harmonize/samples_kept.txt (one sample_id per line, intersection set)

SCRIPT_NAME="01a_sample_match"
source "${PROJ_DIR:?set PROJ_DIR before running}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_file "${INPUT_VCF}"
require_file "${INPUT_COUNTS}"
require_file "${SAMPLE_MANIFEST}"
require_cmd "${BCFTOOLS}"

OUT="${RESULTS_DIR}/01_harmonize"
mkout "${OUT}"

"${BCFTOOLS}" query -l "${INPUT_VCF}" | sort -u > "${OUT}/vcf_samples.txt"
head -1 "${INPUT_COUNTS}" | tr '\t' '\n' | tail -n +2 | sort -u > "${OUT}/rnaseq_samples.txt"
awk -F'\t' 'NR>1 {print $1"\t"$2"\t"$3}' "${SAMPLE_MANIFEST}" > "${OUT}/manifest_ids.tsv"

awk -F'\t' '
    NR==FNR { vcf[$1]=1; next }
    FNR==NR { rna[$1]=1; next }
' "${OUT}/vcf_samples.txt" "${OUT}/rnaseq_samples.txt" >/dev/null

"${RSCRIPT}" - "${OUT}/manifest_ids.tsv" "${OUT}/vcf_samples.txt" "${OUT}/rnaseq_samples.txt" "${OUT}/samples_kept.txt" "${OUT}/samples_dropped.tsv" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
m   <- read.table(args[1], header = FALSE, sep = "\t", col.names = c("sample_id","vcf_id","rnaseq_id"))
vcf <- readLines(args[2])
rna <- readLines(args[3])
m$in_vcf <- m$vcf_id    %in% vcf
m$in_rna <- m$rnaseq_id %in% rna
keep <- m[m$in_vcf & m$in_rna, "sample_id"]
drop <- m[!(m$in_vcf & m$in_rna), ]
writeLines(keep, args[4])
write.table(drop, args[5], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("kept=%d  dropped=%d  (no VCF=%d, no RNA=%d)\n",
            length(keep), nrow(drop), sum(!m$in_vcf), sum(!m$in_rna)))
EOF

log "wrote ${OUT}/samples_kept.txt"
