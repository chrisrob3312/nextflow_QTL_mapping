#!/usr/bin/env Rscript
# PCAforQTL: select expression PCs by BE (Buja-Eyuboglu) permutation test.
# Runs separately for expression and PSI matrices.
# After PC selection, checks correlation between selected PCs and known covariates
# and flags PCs that are largely redundant (|r| > 0.8 with any known covariate
# excluding cytogenetic subtype).

suppressPackageStartupMessages({
  library(data.table)
  if (!requireNamespace("PCAForQTL", quietly = TRUE)) {
    stop("install PCAForQTL from github: remotes::install_github('heatherjzhou/PCAForQTL')")
  }
  library(PCAForQTL)
})

proj   <- Sys.getenv("PROJ_DIR")
maxk   <- as.integer(Sys.getenv("PCAFORQTL_MAX_K", "50"))
manif  <- Sys.getenv("SAMPLE_MANIFEST")
out_dir<- file.path(proj, "results/03_covariates")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

known_cols <- strsplit(Sys.getenv("KNOWN_COVARIATES"), ",")[[1]]
anc_cols   <- strsplit(Sys.getenv("ANCESTRY_COORDS"),  ",")[[1]]
subtype_col<- Sys.getenv("SUBTYPE_COL")

m <- fread(manif)

select_for <- function(matrix_tsv, prefix) {
  d <- fread(matrix_tsv)
  feat <- d[[1]]
  X <- as.matrix(d[, -1, with = FALSE]); rownames(X) <- feat
  X <- X[, colnames(X) %in% m$sample_id, drop = FALSE]
  Xt <- t(X)
  Xt <- scale(Xt, center = TRUE, scale = TRUE)
  pca <- prcomp(Xt, center = FALSE, scale. = FALSE, rank. = maxk)
  scores <- pca$x
  be <- runBE(Xt, B = 20, alpha = 0.05)
  k  <- be$numOfPCsChosen
  message(sprintf("[%s] PCAforQTL BE chose k=%d (max=%d)", prefix, k, maxk))

  sel <- scores[, seq_len(k), drop = FALSE]

  mm <- m[match(rownames(sel), sample_id)]
  numeric_known <- intersect(c(known_cols, anc_cols), names(mm))
  num_df <- as.data.frame(mm[, ..numeric_known])
  num_df[] <- lapply(num_df, function(x) {
    if (is.character(x) || is.factor(x)) as.integer(factor(x)) else as.numeric(x)
  })
  if (ncol(num_df) > 0 && k > 0) {
    cmat <- abs(cor(sel, as.matrix(num_df), use = "pairwise.complete.obs"))
    fwrite(data.table(PC = rownames(cmat), cmat),
           file.path(out_dir, sprintf("%s_pc_vs_known_cor.tsv", prefix)), sep = "\t")
    redundant <- rownames(cmat)[apply(cmat, 1, function(r) any(r > 0.8, na.rm = TRUE))]
    if (length(redundant) > 0)
      message(sprintf("[%s] redundant PCs (|r|>0.8 with known cov): %s",
                      prefix, paste(redundant, collapse = ",")))
    sel <- sel[, !(colnames(sel) %in% redundant), drop = FALSE]
  }

  out <- data.table(sample_id = rownames(sel), sel)
  fwrite(out, file.path(out_dir, sprintf("%s_pcs_selected.tsv", prefix)), sep = "\t")
}

select_for(file.path(proj, "results/02_normalize/expression.inv_norm.tsv"), "expr")
psi_path <- file.path(proj, "results/02_normalize/psi.inv_norm.tsv")
if (file.exists(psi_path)) select_for(psi_path, "psi")
