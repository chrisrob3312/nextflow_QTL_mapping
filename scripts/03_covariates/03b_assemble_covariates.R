#!/usr/bin/env Rscript
# Build covariate tables in tensorQTL format (rows = covariates, columns = samples).
# Primary model:    sex, age, blast_pct, dx_status, batch, GD1..3, expr/psi PCs
# Sensitivity model: + cytogenetic subtype (one-hot, "other" = reference)

suppressPackageStartupMessages({ library(data.table) })

proj    <- Sys.getenv("PROJ_DIR")
manif   <- Sys.getenv("SAMPLE_MANIFEST")
out_dir <- file.path(proj, "results/03_covariates")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

known_cols  <- strsplit(Sys.getenv("KNOWN_COVARIATES"), ",")[[1]]
anc_cols    <- strsplit(Sys.getenv("ANCESTRY_COORDS"),  ",")[[1]]
subtype_col <- Sys.getenv("SUBTYPE_COL")

m <- fread(manif)

encode <- function(df) {
  out <- list()
  for (col in names(df)) {
    v <- df[[col]]
    if (is.numeric(v)) { out[[col]] <- v }
    else {
      f <- factor(v)
      if (nlevels(f) == 2) { out[[col]] <- as.integer(f) - 1L }
      else {
        mm <- model.matrix(~ f - 1)[, -1, drop = FALSE]
        colnames(mm) <- paste0(col, "_", levels(f)[-1])
        for (cn in colnames(mm)) out[[cn]] <- mm[, cn]
      }
    }
  }
  as.data.frame(out, check.names = FALSE)
}

build_cov <- function(pc_file, label) {
  pcs <- fread(pc_file)
  setnames(pcs, "sample_id", "sample_id")
  mm  <- merge(m, pcs, by = "sample_id", sort = FALSE)
  base_cols <- intersect(c(known_cols, anc_cols), names(mm))
  base <- encode(as.data.frame(mm[, ..base_cols]))
  pc_mat <- as.data.frame(mm[, setdiff(names(pcs), "sample_id"), with = FALSE])
  all_cov <- cbind(base, pc_mat)
  rownames(all_cov) <- mm$sample_id

  primary <- t(all_cov)
  fwrite(data.table(id = rownames(primary), primary),
         file.path(out_dir, sprintf("covariates_primary_%s.tsv", label)), sep = "\t")

  sub <- mm[[subtype_col]]
  sub[is.na(sub) | sub == ""] <- "other"
  sub <- factor(sub, levels = c("other", setdiff(unique(sub), "other")))
  sub_mm <- model.matrix(~ sub - 1)[, -1, drop = FALSE]
  colnames(sub_mm) <- paste0("subtype_", levels(sub)[-1])
  sens <- cbind(all_cov, sub_mm)
  sens_t <- t(sens)
  fwrite(data.table(id = rownames(sens_t), sens_t),
         file.path(out_dir, sprintf("covariates_sensitivity_%s.tsv", label)), sep = "\t")
}

build_cov(file.path(out_dir, "expr_pcs_selected.tsv"), "expr")
psi_pc <- file.path(out_dir, "psi_pcs_selected.tsv")
if (file.exists(psi_pc)) build_cov(psi_pc, "psi")
