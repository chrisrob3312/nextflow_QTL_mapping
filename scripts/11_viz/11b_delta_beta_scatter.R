#!/usr/bin/env Rscript
# Δβ scatter: primary vs sensitivity beta for each significant cis-QTL pair,
# colored by the classification from 08b. One panel per (stratum, label).

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

proj  <- Sys.getenv("PROJ_DIR")
in_d  <- file.path(proj, "results/08_sensitivity/comparison")
out_d <- file.path(proj, "results/11_viz/delta_beta"); dir.create(out_d, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(in_d)) { message("no 08_sensitivity comparison output yet; skipping"); quit(save="no") }

fs <- list.files(in_d, pattern = "\\.classified\\.tsv\\.gz$", full.names = TRUE)
if (!length(fs)) { message("no classified files; skipping"); quit(save="no") }

palette <- c(robust = "grey60", subtype_attenuated = "firebrick",
             subtype_amplified = "steelblue", sign_flipped = "purple",
             intermediate = "goldenrod")

summary_rows <- list()
for (f in fs) {
  d <- fread(f)
  if (!nrow(d)) next
  tag <- sub("\\.classified\\.tsv\\.gz$", "", basename(f))
  p <- ggplot(d, aes(slope_primary, slope_sens, color = class)) +
    geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed") +
    geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
    geom_point(alpha = 0.7, size = 1.2) +
    scale_color_manual(values = palette) +
    theme_minimal(base_size = 11) +
    labs(title = tag,
         x = expression(beta[primary]),
         y = expression(beta[sensitivity]),
         color = "Class")
  ggsave(file.path(out_d, paste0(tag, ".delta_beta.png")), p,
         width = 7, height = 5, dpi = 150)
  summary_rows[[length(summary_rows)+1]] <-
    d[, .(n = .N), by = class][, file := tag]
}
if (length(summary_rows))
  fwrite(rbindlist(summary_rows, fill = TRUE),
         file.path(out_d, "class_counts.tsv"), sep = "\t")
