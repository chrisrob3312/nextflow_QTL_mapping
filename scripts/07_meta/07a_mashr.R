#!/usr/bin/env Rscript
# Cross-ancestry meta-analysis via mashr.
# Treats each "ok" stratum from 06a as a condition; fits canonical + data-driven
# covariance, returns posterior weights → identifies shared vs ancestry-specific
# cis-QTL effects.
#
# Inputs : results/06_qtl/perstratum/<S>/expr/expr.cis_qtl_pairs.<chr>.parquet
#          (same for psi)
# Output : results/07_meta/mashr_<expr|psi>.posterior.tsv.gz
#          results/07_meta/mashr_<expr|psi>.fitted.rds

suppressPackageStartupMessages({
  library(data.table); library(arrow)
  if (!requireNamespace("mashr", quietly = TRUE))
    stop("install mashr: install.packages('mashr')")
  library(mashr); library(ashr)
})

proj   <- Sys.getenv("PROJ_DIR")
status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]
out_dir<- file.path(proj, "results/07_meta"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (length(ok) < 2) { message("need >=2 ok strata for mashr; skipping"); quit(save="no") }

load_perstratum <- function(label) {
  per <- list()
  for (s in ok) {
    files <- list.files(file.path(proj, "results/06_qtl/perstratum", s, label),
                        pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
    if (!length(files)) next
    dt <- rbindlist(lapply(files, function(f) as.data.table(read_parquet(f))), fill = TRUE)
    per[[s]] <- dt[, .(pair = paste(phenotype_id, variant_id, sep="|"),
                       beta = slope, se = slope_se)]
  }
  per
}

run_mash <- function(label) {
  per <- load_perstratum(label)
  if (length(per) < 2) { message("not enough strata for ", label); return(invisible()) }
  shared_pairs <- Reduce(intersect, lapply(per, `[[`, "pair"))
  if (length(shared_pairs) < 1000) {
    message(sprintf("[%s] only %d shared pairs across strata", label, length(shared_pairs)))
  }
  Bhat <- sapply(per, function(d) d[match(shared_pairs, pair), beta])
  Shat <- sapply(per, function(d) d[match(shared_pairs, pair), se])

  data <- mash_set_data(Bhat, Shat)
  Vhat <- estimate_null_correlation_simple(data)
  data <- mash_update_data(data, V = Vhat)

  U.c <- cov_canonical(data)
  m.1by1 <- mash_1by1(data)
  strong <- get_significant_results(m.1by1, 0.05)
  if (length(strong) > 100) {
    U.pca <- cov_pca(data, npc = min(5, ncol(Bhat)), subset = strong)
    U.ed  <- cov_ed(data, U.pca, subset = strong)
    fit   <- mash(data, c(U.c, U.ed))
  } else {
    fit <- mash(data, U.c)
  }

  post <- data.table(
    pair = shared_pairs,
    lfsr_min = apply(get_lfsr(fit), 1, min),
    n_shared = rowSums(get_lfsr(fit) < 0.05),
    spec_strata = apply(get_lfsr(fit), 1, function(x) {
      paste(colnames(get_lfsr(fit))[x < 0.05], collapse = ",")
    })
  )
  post[, c("phenotype_id","variant_id") := tstrsplit(pair, "|", fixed = TRUE)]
  fwrite(post, file.path(out_dir, sprintf("mashr_%s.posterior.tsv.gz", label)), sep = "\t")
  saveRDS(fit, file.path(out_dir, sprintf("mashr_%s.fitted.rds", label)))
}

run_mash("expr")
if (length(list.files(file.path(proj, "results/06_qtl/perstratum"), "psi", recursive=TRUE)))
  run_mash("psi")
