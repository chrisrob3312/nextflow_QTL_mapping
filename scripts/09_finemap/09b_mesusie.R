#!/usr/bin/env Rscript
# Multi-ancestry fine-mapping via MESuSiE (Zou et al. 2024).
# For each phenotype with hits in >=2 ok strata, build per-ancestry z-vectors
# and per-ancestry LD matrices over the union of cis variants, then run
# meSuSie_core. Outputs ancestry-shared and ancestry-specific credible sets.
#
# Output:
#   results/09_finemap/mesusie/<expr|psi>/<phenotype_id>.cs.tsv      # ancestry-shared CSs
#   results/09_finemap/mesusie/<expr|psi>/<phenotype_id>.spec.tsv    # ancestry-specific CSs
#   results/09_finemap/mesusie/<expr|psi>/summary.tsv

suppressPackageStartupMessages({
  library(data.table); library(arrow)
  if (!requireNamespace("MESuSiE", quietly = TRUE))
    stop("install MESuSiE from github: remotes::install_github('borangao/MESuSiE')")
  library(MESuSiE)
})

proj   <- Sys.getenv("PROJ_DIR")
p_sug  <- as.numeric(Sys.getenv("SUGGESTIVE_P", "1e-5"))
L_max  <- as.integer(Sys.getenv("MESUSIE_L_MAX", "10"))
cover  <- as.numeric(Sys.getenv("MESUSIE_COVERAGE", "0.95"))
bcft   <- Sys.getenv("BCFTOOLS", "bcftools")

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]
if (length(ok) < 2) { message("need >=2 ok strata for MESuSiE; skipping"); quit(save="no") }

load_pairs <- function(dir) {
  fs <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
}

read_dosage <- function(vcf_path, variants) {
  ids_file <- tempfile(); writeLines(variants, ids_file)
  cmd <- sprintf("%s view -i 'ID=@%s' %s -Ou | %s query -f '%%ID[\\t%%DS]\\n'",
                 shQuote(bcft), shQuote(ids_file), shQuote(vcf_path), shQuote(bcft))
  raw <- fread(cmd = cmd, header = FALSE, sep = "\t")
  unlink(ids_file)
  ids <- raw$V1
  mat <- as.matrix(raw[, -1]); rownames(mat) <- ids
  mat
}

run_mesusie <- function(lbl) {
  out_d <- file.path(proj, "results/09_finemap/mesusie", lbl)
  dir.create(out_d, showWarnings = FALSE, recursive = TRUE)
  per_stratum <- list()
  for (s in ok) {
    pairs <- load_pairs(file.path(proj, "results/06_qtl/perstratum", s, lbl))
    if (is.null(pairs)) next
    per_stratum[[s]] <- pairs
  }
  if (length(per_stratum) < 2) return(invisible())

  candidate_genes <- Reduce(union, lapply(per_stratum, function(d)
    unique(d[pval_nominal < p_sug, phenotype_id])))

  summary <- list()
  for (g in candidate_genes) {
    have <- vapply(per_stratum, function(d) g %in% d$phenotype_id, logical(1))
    strata_use <- names(per_stratum)[have]
    if (length(strata_use) < 2) next

    var_union <- Reduce(intersect, lapply(strata_use, function(s)
      per_stratum[[s]][phenotype_id == g, variant_id]))
    if (length(var_union) < 5) next

    z_list <- list(); R_list <- list(); n_list <- c()
    skip <- FALSE
    for (s in strata_use) {
      vcf <- file.path(proj, "results/06_qtl/perstratum", s, lbl, "genotypes.vcf.gz")
      if (!file.exists(vcf)) { skip <- TRUE; break }
      d <- per_stratum[[s]][phenotype_id == g & variant_id %in% var_union]
      d <- d[match(var_union, variant_id)]
      z_list[[s]] <- d$slope / d$slope_se
      G <- tryCatch(read_dosage(vcf, var_union), error = function(e) NULL)
      if (is.null(G)) { skip <- TRUE; break }
      G <- G[match(var_union, rownames(G)), , drop = FALSE]
      R_list[[s]] <- cor(t(G), use = "pairwise.complete.obs")
      n_list[s]   <- ncol(G)
    }
    if (skip) next

    fit <- tryCatch(
      meSuSie_core(R_mat_list = R_list, z_vec_list = z_list, n_vec = n_list,
                   L = L_max, coverage = cover),
      error = function(e) { message(g, ": ", e$message); NULL })
    if (is.null(fit)) next

    cs <- fit$cs
    if (length(cs) == 0) next
    cs_dt <- rbindlist(lapply(seq_along(cs), function(i) {
      data.table(phenotype_id = g, cs_id = i,
                 variant_id = var_union[cs[[i]]$cs_index],
                 pip = cs[[i]]$pip,
                 effect_class = cs[[i]]$class)
    }))
    fwrite(cs_dt[effect_class == "shared"],
           file.path(out_d, paste0(g, ".cs.tsv")), sep = "\t")
    fwrite(cs_dt[effect_class != "shared"],
           file.path(out_d, paste0(g, ".spec.tsv")), sep = "\t")
    summary[[length(summary) + 1]] <- data.table(
      phenotype_id = g, strata_used = paste(strata_use, collapse = ","),
      n_cs = length(cs),
      n_shared = sum(cs_dt$effect_class == "shared"),
      n_specific = sum(cs_dt$effect_class != "shared"))
  }
  if (length(summary))
    fwrite(rbindlist(summary), file.path(out_d, "summary.tsv"), sep = "\t")
}

run_mesusie("expr")
if (length(list.files(file.path(proj, "results/06_qtl/perstratum"),
                      pattern = "psi", recursive = TRUE)))
  run_mesusie("psi")
