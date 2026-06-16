#!/usr/bin/env Rscript
# GTEx-style expression normalization for cis-eQTL.
#  1. filter genes by expression in fraction of samples
#  2. TMM size factors (edgeR)
#  3. inverse-normal transform per gene
# Input : featureCounts matrix (gene_id + sample columns)
# Output: results/02_normalize/expression.inv_norm.tsv
#         results/02_normalize/expression.tmm_logcpm.tsv  (for PCAforQTL)

suppressPackageStartupMessages({
  library(edgeR)
  library(data.table)
})

proj    <- Sys.getenv("PROJ_DIR")
counts_f<- Sys.getenv("INPUT_COUNTS")
keep_f  <- file.path(proj, "results/01_harmonize/samples_kept.txt")
manifest<- Sys.getenv("SAMPLE_MANIFEST")
out_dir <- file.path(proj, "results/02_normalize")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tpm_min  <- as.numeric(Sys.getenv("EXPR_TPM_MIN",   "0.1"))
cnt_min  <- as.numeric(Sys.getenv("EXPR_COUNT_MIN", "6"))
frac_min <- as.numeric(Sys.getenv("EXPR_FRAC_SAMPLES", "0.20"))

m   <- fread(manifest)
keep<- readLines(keep_f)
m   <- m[sample_id %in% keep]

raw <- fread(counts_f)
gene_col <- names(raw)[1]
cols_use <- intersect(m$rnaseq_id, names(raw))
stopifnot(length(cols_use) == nrow(m))
mat <- as.matrix(raw[, ..cols_use]); rownames(mat) <- raw[[gene_col]]
colnames(mat) <- m$sample_id[match(cols_use, m$rnaseq_id)]

n_samples <- ncol(mat)
expressed <- (rowSums(mat >= cnt_min) >= frac_min * n_samples)
mat <- mat[expressed, , drop = FALSE]
message(sprintf("genes retained after count filter: %d / %d",
                nrow(mat), length(expressed)))

dge <- DGEList(counts = mat)
dge <- calcNormFactors(dge, method = "TMM")
log_cpm <- cpm(dge, log = TRUE, prior.count = 1)

inv_norm <- function(x) {
  r <- rank(x, ties.method = "average", na.last = "keep")
  qnorm(r / (sum(!is.na(x)) + 1))
}
expr_int <- t(apply(log_cpm, 1, inv_norm))
colnames(expr_int) <- colnames(log_cpm)

fwrite(data.table(gene_id = rownames(log_cpm), log_cpm),
       file.path(out_dir, "expression.tmm_logcpm.tsv"), sep = "\t")
fwrite(data.table(gene_id = rownames(expr_int), expr_int),
       file.path(out_dir, "expression.inv_norm.tsv"), sep = "\t")

message("done: ", out_dir)
