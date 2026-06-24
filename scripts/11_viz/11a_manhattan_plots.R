#!/usr/bin/env Rscript
# Manhattan plots per stratum per phenotype label.
# For each (stratum, expr|psi): pulls nominal pass parquets, takes the most
# significant variant per phenotype (gene/event) for plotting, then writes a
# genome-wide Manhattan PNG. Also writes a per-stratum hit summary TSV.

suppressPackageStartupMessages({
  library(data.table); library(arrow); library(ggplot2)
})

proj  <- Sys.getenv("PROJ_DIR")
p_sug <- as.numeric(Sys.getenv("SUGGESTIVE_P", "1e-5"))
out_d <- file.path(proj, "results/11_viz/manhattan")
dir.create(out_d, showWarnings = FALSE, recursive = TRUE)

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]

manhattan <- function(top_dt, title, png_path) {
  parts <- tstrsplit(top_dt$variant_id, "_", fixed = TRUE)
  top_dt[, chr := sub("^chr","", parts[[1]])]
  top_dt[, pos := as.integer(parts[[2]])]
  chrom_order <- as.character(c(1:22, "X","Y","MT"))
  top_dt[, chr := factor(chr, levels = chrom_order)]
  top_dt <- top_dt[!is.na(chr)][order(chr, pos)]
  top_dt[, x := seq_len(.N)]
  top_dt[, neglogp := -log10(pmax(pval_nominal, 1e-300))]
  axes <- top_dt[, .(mid = mean(x)), by = chr]

  p <- ggplot(top_dt, aes(x, neglogp, color = chr)) +
    geom_point(size = 0.6, alpha = 0.7) +
    scale_color_manual(values = rep(c("grey30","steelblue"), length(chrom_order))) +
    geom_hline(yintercept = -log10(p_sug), color = "red", linetype = "dashed") +
    geom_hline(yintercept = -log10(5e-8), color = "darkred", linetype = "dotted") +
    scale_x_continuous(breaks = axes$mid, labels = axes$chr) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(size = 7)) +
    labs(title = title, x = "Chromosome", y = expression(-log[10](p[nominal])))
  ggsave(png_path, p, width = 10, height = 4, dpi = 150)
}

summary_rows <- list()
for (s in ok) {
  for (lbl in c("expr","psi")) {
    dir <- file.path(proj, "results/06_qtl/perstratum", s, lbl)
    fs  <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
    if (!length(fs)) next
    d <- rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
    top <- d[, .SD[which.min(pval_nominal)], by = phenotype_id]
    manhattan(copy(top), sprintf("%s | %s | top-per-phenotype", s, lbl),
              file.path(out_d, sprintf("%s_%s.manhattan.png", s, lbl)))
    n_sug <- sum(top$pval_nominal < p_sug)
    n_5e8 <- sum(top$pval_nominal < 5e-8)
    summary_rows[[length(summary_rows)+1]] <- data.table(
      stratum = s, label = lbl, n_phenotypes = nrow(top),
      n_suggestive = n_sug, n_gwsig = n_5e8)
    message(sprintf("[%s/%s] phenotypes=%d  suggestive=%d  gw-sig=%d",
                    s, lbl, nrow(top), n_sug, n_5e8))
  }
}
if (length(summary_rows))
  fwrite(rbindlist(summary_rows), file.path(out_d, "hit_summary.tsv"), sep = "\t")
