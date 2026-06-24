#!/usr/bin/env Rscript
# Sample QC report card — run BEFORE launching stages 2+ to sanity-check the
# cohort and surface problems early.
#
# Generates:
#   results/00_qc_report/sample_qc.md          # markdown summary
#   results/00_qc_report/strata_counts.tsv     # per-stratum N and pooling status
#   results/00_qc_report/grafanc_gd_scatter.png
#   results/00_qc_report/covariate_distributions.png
#   results/00_qc_report/expression_pc_vs_gd.png   (concordance proxy)
#   results/00_qc_report/sample_concordance.tsv    # flags potential ID swaps

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

proj  <- Sys.getenv("PROJ_DIR")
manif <- fread(Sys.getenv("SAMPLE_MANIFEST"))
out_d <- file.path(proj, "results/00_qc_report"); dir.create(out_d, showWarnings = FALSE, recursive = TRUE)

keep_f <- file.path(proj, "results/01_harmonize/samples_kept.txt")
if (!file.exists(keep_f)) {
  message("samples_kept.txt missing - run 01a_sample_match.sh first")
  quit(save = "no", status = 1)
}
keep <- readLines(keep_f); m <- manif[sample_id %in% keep]

min_per <- as.integer(Sys.getenv("MIN_N_PER_STRATUM", "40"))
min_flr <- as.integer(Sys.getenv("MIN_N_HARD_FLOOR", "15"))
counts  <- m[, .N, by = grafanc_group][order(-N)]
counts[, status := fifelse(N < min_flr, "pooled_to_OTHER",
                  fifelse(N < min_per, "pooled_only", "ok"))]
fwrite(counts, file.path(out_d, "strata_counts.tsv"), sep = "\t")

p1 <- ggplot(m, aes(GD1, GD2, color = grafanc_group)) +
  geom_point(alpha = 0.7, size = 2) +
  theme_minimal(base_size = 12) +
  labs(title = "GrafAnc continental coordinates", x = "GD1", y = "GD2")
ggsave(file.path(out_d, "grafanc_gd_scatter.png"), p1, width = 7, height = 5, dpi = 150)

num_cols <- intersect(c("age","blast_pct","GD1","GD2","GD3"), names(m))
mm_long  <- melt(m[, c("sample_id","grafanc_group", num_cols), with = FALSE],
                 id.vars = c("sample_id","grafanc_group"))
p2 <- ggplot(mm_long, aes(grafanc_group, value)) +
  geom_violin(fill = "steelblue", alpha = 0.6) + geom_jitter(width = 0.1, size = 0.5) +
  facet_wrap(~variable, scales = "free_y") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Covariate distributions by stratum")
ggsave(file.path(out_d, "covariate_distributions.png"), p2, width = 9, height = 6, dpi = 150)

expr_f <- file.path(proj, "results/02_normalize/expression.inv_norm.tsv")
conc_df <- NULL
if (file.exists(expr_f)) {
  expr <- fread(expr_f); X <- as.matrix(expr[, -1]); rownames(X) <- expr$gene_id
  X <- X[, colnames(X) %in% m$sample_id, drop = FALSE]
  vrs <- apply(X, 1, var, na.rm = TRUE)
  top <- order(vrs, decreasing = TRUE)[seq_len(min(2000, length(vrs)))]
  pr  <- prcomp(t(X[top, ]), center = TRUE, scale. = FALSE, rank. = 5)
  pcs <- as.data.table(pr$x); pcs[, sample_id := rownames(pr$x)]
  mm  <- merge(pcs, m[, .(sample_id, grafanc_group, GD1, GD2, GD3)], by = "sample_id")
  p3 <- ggplot(mm, aes(PC1, PC2, color = grafanc_group)) +
    geom_point(alpha = 0.7) + theme_minimal() +
    labs(title = "Expression PCs by ancestry stratum",
         subtitle = "Top expression PCs should NOT cluster by ancestry after normalization")
  ggsave(file.path(out_d, "expression_pc_vs_gd.png"), p3, width = 7, height = 5, dpi = 150)

  cors <- sapply(seq_len(ncol(pr$x)), function(i) {
    cor(pr$x[, i], mm[match(rownames(pr$x), sample_id), GD1], use = "complete.obs")
  })
  conc_df <- data.table(PC = colnames(pr$x), cor_with_GD1 = round(cors, 3))
  fwrite(conc_df, file.path(out_d, "expr_pc_vs_gd1_cor.tsv"), sep = "\t")

  for_z <- as.data.table(scale(pr$x[, 1:5]))
  for_z[, sample_id := rownames(pr$x)]
  for_z[, max_abs_z := apply(.SD, 1, function(x) max(abs(x))), .SDcols = paste0("PC", 1:5)]
  swaps <- for_z[max_abs_z > 5, .(sample_id, max_abs_z)]
  fwrite(swaps, file.path(out_d, "sample_concordance.tsv"), sep = "\t")
}

md <- c(
  "# Sample QC report card",
  "",
  sprintf("- Total samples in manifest: **%d**", nrow(manif)),
  sprintf("- Samples passing harmonization (VCF n RNA n manifest): **%d**", nrow(m)),
  "",
  "## Strata counts",
  "",
  paste(capture.output(print(counts, row.names = FALSE)), collapse = "\n"),
  "",
  sprintf("- Stratum threshold (run stratified QTL): N >= %d", min_per),
  sprintf("- Hard floor (pool to OTHER): N < %d", min_flr),
  "",
  "## Plots",
  "",
  "- `grafanc_gd_scatter.png` - GrafAnc GD1 vs GD2 colored by stratum",
  "- `covariate_distributions.png` - age, blast_pct, GD1-3 per stratum",
  if (!is.null(conc_df)) "- `expression_pc_vs_gd.png` - expression PCs colored by stratum" else "",
  "",
  if (!is.null(conc_df)) "## Expression PC vs GD1 correlation" else "",
  if (!is.null(conc_df)) paste(capture.output(print(conc_df, row.names = FALSE)), collapse = "\n") else "",
  "",
  "## Likely ID swaps (expression PC z > 5)",
  "",
  if (!is.null(conc_df) && file.exists(file.path(out_d, "sample_concordance.tsv")))
      "See `sample_concordance.tsv`" else "No expression matrix available yet."
)
writeLines(md, file.path(out_d, "sample_qc.md"))
message("wrote ", out_d)
