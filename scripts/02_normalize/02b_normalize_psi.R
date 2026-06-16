#!/usr/bin/env Rscript
# SplAdder PSI normalization for sQTL.
# Expects SplAdder's per-event PSI matrix (events × samples) — one per event type
# (exon_skip, alt_5prime, alt_3prime, intron_retention, mult_exon_skip).
# Concatenates all event types, filters by coverage and variance, and applies INT.
#
# Input  : ${INPUT_SPLADDER_DIR}/merge_graphs_<event>_C3.confirmed.psi.tsv (typical default)
# Output : results/02_normalize/psi.inv_norm.tsv
#          results/02_normalize/psi.event_map.tsv  (event_id -> chrom, start, end, gene, type)

suppressPackageStartupMessages({ library(data.table) })

proj    <- Sys.getenv("PROJ_DIR")
spl_dir <- Sys.getenv("INPUT_SPLADDER_DIR")
keep_f  <- file.path(proj, "results/01_harmonize/samples_kept.txt")
manifest<- Sys.getenv("SAMPLE_MANIFEST")
out_dir <- file.path(proj, "results/02_normalize")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_samp <- as.integer(Sys.getenv("PSI_MIN_SAMPLES",  "10"))
min_var  <- as.numeric(Sys.getenv("PSI_MIN_VARIANCE", "0.005"))

m   <- fread(manifest)
keep<- readLines(keep_f)
m   <- m[sample_id %in% keep]

event_types <- c("exon_skip", "alt_5prime", "alt_3prime",
                 "intron_retention", "mult_exon_skip")

psi_list <- list(); meta_list <- list()
for (et in event_types) {
  patt <- sprintf(".*%s.*psi.*tsv$", et)
  f <- list.files(spl_dir, pattern = patt, full.names = TRUE, recursive = TRUE)
  if (length(f) == 0) { message("skip ", et, ": no file"); next }
  d <- fread(f[1])
  meta_cols <- intersect(c("event_id","contig","start","end","gene_name","strand"), names(d))
  sample_cols <- setdiff(names(d), meta_cols)
  cols_use <- intersect(m$rnaseq_id, sample_cols)
  mat <- as.matrix(d[, ..cols_use])
  rownames(mat) <- paste0(et, ":", d[[meta_cols[1]]])
  meta <- d[, ..meta_cols]; meta[, event_type := et]
  meta[, event_id := paste0(et, ":", get(meta_cols[1]))]
  psi_list[[et]] <- mat; meta_list[[et]] <- meta
}
stopifnot(length(psi_list) > 0)

psi_mat <- do.call(rbind, psi_list)
meta    <- rbindlist(meta_list, fill = TRUE)

ok_cov <- rowSums(!is.na(psi_mat)) >= min_samp
vars   <- apply(psi_mat, 1, var, na.rm = TRUE)
ok     <- ok_cov & (vars >= min_var) & !is.na(vars)
message(sprintf("events kept: %d / %d", sum(ok), length(ok)))
psi_mat <- psi_mat[ok, , drop = FALSE]
meta    <- meta[event_id %in% rownames(psi_mat)]

colnames(psi_mat) <- m$sample_id[match(colnames(psi_mat), m$rnaseq_id)]

inv_norm <- function(x) {
  r <- rank(x, ties.method = "average", na.last = "keep")
  qnorm(r / (sum(!is.na(x)) + 1))
}
psi_int <- t(apply(psi_mat, 1, inv_norm))
colnames(psi_int) <- colnames(psi_mat)

fwrite(data.table(event_id = rownames(psi_int), psi_int),
       file.path(out_dir, "psi.inv_norm.tsv"), sep = "\t")
fwrite(meta, file.path(out_dir, "psi.event_map.tsv"), sep = "\t")
message("done: ", out_dir)
