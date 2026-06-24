#!/usr/bin/env Rscript
# LocusZoom-style plot for the top N cis hits per stratum.
# Lightweight in-pipeline implementation using ggplot2 + in-sample LD
# (no external recombination/gene annotation track required — keep deps minimal).
#
# For each top hit per stratum/label, generates a PNG showing:
#   y = -log10(p) of cis variants in the gene window
#   color = r^2 with the lead variant (computed in-sample from stratum VCF)
#   vertical line at the gene TSS / event midpoint

suppressPackageStartupMessages({
  library(data.table); library(arrow); library(ggplot2)
})

proj      <- Sys.getenv("PROJ_DIR")
top_n     <- as.integer(Sys.getenv("LOCUSZOOM_TOP_N", "20"))
bcft      <- Sys.getenv("BCFTOOLS", "bcftools")
out_d     <- file.path(proj, "results/11_viz/locuszoom"); dir.create(out_d, showWarnings = FALSE, recursive = TRUE)

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]

load_pairs <- function(dir) {
  fs <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
}

read_dosage <- function(vcf, vars) {
  ids <- tempfile(); writeLines(vars, ids)
  cmd <- sprintf("%s view -i 'ID=@%s' %s -Ou | %s query -f '%%ID[\\t%%DS]\\n'",
                 shQuote(bcft), shQuote(ids), shQuote(vcf), shQuote(bcft))
  raw <- tryCatch(fread(cmd = cmd, header = FALSE, sep = "\t"),
                  error = function(e) NULL)
  unlink(ids)
  if (is.null(raw) || nrow(raw) == 0) return(NULL)
  mat <- as.matrix(raw[, -1]); rownames(mat) <- raw$V1; mat
}

plot_locus <- function(d, lead_var, title, png) {
  parts <- tstrsplit(d$variant_id, "_", fixed = TRUE)
  d[, pos := as.integer(parts[[2]])]
  d[, neglogp := -log10(pmax(pval_nominal, 1e-300))]
  d[, r2_bin := cut(r2, breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, 1.01),
                     labels = c("<0.2","0.2-0.4","0.4-0.6","0.6-0.8",">=0.8"))]
  lead_pos <- d[variant_id == lead_var, pos][1]
  p <- ggplot(d, aes(pos / 1e6, neglogp, color = r2_bin)) +
    geom_point(size = 1.5, alpha = 0.85) +
    geom_point(data = d[variant_id == lead_var],
               shape = 23, fill = "purple", size = 4, color = "black") +
    geom_vline(xintercept = lead_pos / 1e6, color = "grey50", linetype = "dotted") +
    scale_color_manual(values = c("<0.2"="navy","0.2-0.4"="steelblue",
                                  "0.4-0.6"="forestgreen","0.6-0.8"="orange",
                                  ">=0.8"="firebrick"),
                        drop = FALSE) +
    theme_classic(base_size = 11) +
    labs(title = title, x = "Position (Mb)",
         y = expression(-log[10](p[nominal])), color = expression(r^2))
  ggsave(png, p, width = 7, height = 4, dpi = 150)
}

for (s in ok) {
  for (lbl in c("expr","psi")) {
    dir <- file.path(proj, "results/06_qtl/perstratum", s, lbl)
    pairs <- load_pairs(dir); if (is.null(pairs)) next
    stratum_vcf <- file.path(dir, "genotypes.vcf.gz")
    if (!file.exists(stratum_vcf)) next

    top <- pairs[, .SD[which.min(pval_nominal)], by = phenotype_id]
    top <- top[order(pval_nominal)][seq_len(min(top_n, .N))]
    out_sub <- file.path(out_d, s, lbl); dir.create(out_sub, showWarnings = FALSE, recursive = TRUE)

    for (i in seq_len(nrow(top))) {
      g <- top$phenotype_id[i]; lead <- top$variant_id[i]
      d <- pairs[phenotype_id == g]
      G <- read_dosage(stratum_vcf, d$variant_id)
      if (is.null(G) || !(lead %in% rownames(G))) next
      G <- G[match(d$variant_id, rownames(G)), , drop = FALSE]
      r2 <- cor(t(G), t(G[lead, , drop = FALSE]), use = "pairwise.complete.obs")^2
      d[, r2 := as.numeric(r2)]
      plot_locus(d, lead, sprintf("%s | %s | %s", s, lbl, g),
                 file.path(out_sub, sprintf("%s.locuszoom.png", g)))
    }
  }
}
