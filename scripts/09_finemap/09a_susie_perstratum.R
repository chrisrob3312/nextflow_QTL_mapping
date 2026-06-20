#!/usr/bin/env Rscript
# Per-stratum cis fine-mapping with SuSiE-RSS.
# For each phenotype with at least one cis hit passing p < SUGGESTIVE_P in the
# stratum's nominal scan, take all cis variants in the gene's window, extract
# z-scores from the nominal pass and an in-sample LD matrix from the stratum's
# QC'd VCF, and run susie_rss.
#
# Output (per stratum, per phenotype label):
#   results/09_finemap/susie/<S>/<expr|psi>/<phenotype_id>.cs.tsv
#   results/09_finemap/susie/<S>/<expr|psi>/<phenotype_id>.pip.tsv
#   results/09_finemap/susie/<S>/<expr|psi>/summary.tsv

suppressPackageStartupMessages({
  library(data.table); library(arrow); library(Matrix)
  if (!requireNamespace("susieR", quietly = TRUE))
    stop("install susieR: install.packages('susieR')")
  library(susieR)
})

proj  <- Sys.getenv("PROJ_DIR")
p_sug <- as.numeric(Sys.getenv("SUGGESTIVE_P", "1e-5"))
cis_w <- as.integer(Sys.getenv("CIS_WINDOW_BP", "1000000"))
L_max <- as.integer(Sys.getenv("SUSIE_L_MAX", "10"))
coverage <- as.numeric(Sys.getenv("SUSIE_COVERAGE", "0.95"))
bcft  <- Sys.getenv("BCFTOOLS", "bcftools")

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]

load_pairs <- function(dir) {
  fs <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
}

# Extract a dosage matrix for a list of variants from a stratum-subset VCF.
read_dosage <- function(vcf_path, variants) {
  ids_file <- tempfile(); writeLines(variants, ids_file)
  cmd <- sprintf("%s view -i 'ID=@%s' %s -Ou | %s query -f '%%ID[\\t%%DS]\\n'",
                 shQuote(bcft), shQuote(ids_file), shQuote(vcf_path), shQuote(bcft))
  raw <- fread(cmd = cmd, header = FALSE, sep = "\t")
  unlink(ids_file)
  ids <- raw$V1
  mat <- as.matrix(raw[, -1])
  rownames(mat) <- ids
  mat
}

finemap_one <- function(s, lbl, pheno_id, pairs_dt, stratum_vcf) {
  d <- pairs_dt[phenotype_id == pheno_id]
  if (!nrow(d)) return(NULL)
  vars <- d$variant_id
  G <- tryCatch(read_dosage(stratum_vcf, vars), error = function(e) NULL)
  if (is.null(G) || ncol(G) < 30) return(NULL)
  G <- G[match(vars, rownames(G)), , drop = FALSE]
  G <- G[!is.na(rowSums(G)), , drop = FALSE]
  if (nrow(G) < 5) return(NULL)
  R <- cor(t(G), use = "pairwise.complete.obs")
  z <- d[match(rownames(G), variant_id), slope / slope_se]
  n <- ncol(G)

  fit <- tryCatch(
    susie_rss(z = z, R = R, n = n, L = L_max, coverage = coverage,
              estimate_residual_variance = FALSE, refine = TRUE),
    error = function(e) NULL)
  if (is.null(fit) || is.null(fit$sets$cs)) return(NULL)
  list(fit = fit, vars = rownames(G), z = z)
}

for (s in ok) {
  for (lbl in c("expr","psi")) {
    pairs_dir <- file.path(proj, "results/06_qtl/perstratum", s, lbl)
    pairs <- load_pairs(pairs_dir); if (is.null(pairs)) next
    hit_genes <- unique(pairs[pval_nominal < p_sug, phenotype_id])
    if (!length(hit_genes)) next

    out_dir <- file.path(proj, "results/09_finemap/susie", s, lbl)
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    stratum_vcf <- file.path(proj, "results/06_qtl/perstratum", s, lbl, "genotypes.vcf.gz")
    if (!file.exists(stratum_vcf)) next

    summary <- list()
    for (g in hit_genes) {
      res <- finemap_one(s, lbl, g, pairs, stratum_vcf)
      if (is.null(res)) next
      cs_dt <- rbindlist(lapply(seq_along(res$fit$sets$cs), function(i) {
        idx <- res$fit$sets$cs[[i]]
        data.table(phenotype_id = g, cs_id = i,
                   variant_id = res$vars[idx],
                   pip = res$fit$pip[idx])
      }))
      pip_dt <- data.table(phenotype_id = g, variant_id = res$vars,
                           pip = res$fit$pip)
      fwrite(cs_dt,  file.path(out_dir, paste0(g, ".cs.tsv")),  sep = "\t")
      fwrite(pip_dt, file.path(out_dir, paste0(g, ".pip.tsv")), sep = "\t")
      summary[[length(summary) + 1]] <- data.table(
        phenotype_id = g, n_cs = length(res$fit$sets$cs),
        n_vars_in_cs = length(unique(cs_dt$variant_id)))
    }
    if (length(summary)) {
      fwrite(rbindlist(summary), file.path(out_dir, "summary.tsv"), sep = "\t")
      message(sprintf("[%s/%s] fine-mapped %d phenotypes", s, lbl, length(summary)))
    }
  }
}
