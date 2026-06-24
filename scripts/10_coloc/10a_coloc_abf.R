#!/usr/bin/env Rscript
# coloc.abf colocalization between cis-QTL hits and GWAS sumstats.
#
# For each (stratum, phenotype with QTL hit at p < SUGGESTIVE_P, GWAS trait):
#   1. Pull QTL nominal summary stats in the cis window for the phenotype.
#   2. Pull overlapping GWAS sumstats in the same window.
#   3. Harmonize alleles (flip beta sign on allele swap; drop strand-ambiguous SNPs).
#   4. Run coloc.abf -> PP.H0..PP.H4.
#
# A "colocalization hit" by convention is PP.H4 > 0.8 (shared causal variant)
# and PP.H4 > PP.H3 (vs distinct causal variants). Threshold configurable.
#
# Inputs:
#   ${PROJ_DIR}/config/gwas_sumstats.tsv    GWAS manifest (see template)
#   results/06_qtl/perstratum/<S>/<lbl>/cis_qtl_pairs.<chr>.parquet
# Output:
#   results/10_coloc/<lbl>/<S>__<trait>.results.tsv.gz
#   results/10_coloc/coloc_summary.tsv

suppressPackageStartupMessages({
  library(data.table); library(arrow)
  if (!requireNamespace("coloc", quietly = TRUE))
    stop("install coloc: install.packages('coloc')")
  library(coloc)
})

proj      <- Sys.getenv("PROJ_DIR")
gwas_man  <- Sys.getenv("GWAS_SUMSTATS_MANIFEST", file.path(proj, "config/gwas_sumstats.tsv"))
p_sug     <- as.numeric(Sys.getenv("SUGGESTIVE_P", "1e-5"))
cis_w     <- as.integer(Sys.getenv("CIS_WINDOW_BP", "1000000"))
pp4_thr   <- as.numeric(Sys.getenv("COLOC_PP4_MIN", "0.8"))

if (!file.exists(gwas_man)) {
  message("no GWAS manifest at ", gwas_man, "; copy template and fill in. Skipping.")
  quit(save = "no", status = 0)
}

manifest <- fread(gwas_man, comment.char = "#")
required <- c("trait","file","build","col_chr","col_pos","col_ea","col_oa",
              "col_beta","col_se","col_p","default_n","type","cc_ratio","ancestry")
miss <- setdiff(required, names(manifest))
if (length(miss)) stop("manifest missing required cols: ", paste(miss, collapse = ","))

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]
out_d  <- file.path(proj, "results/10_coloc"); dir.create(out_d, showWarnings=FALSE, recursive=TRUE)

load_pairs <- function(dir) {
  fs <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
}

# Read a GWAS sumstat file and rename columns to canonical names.
load_gwas <- function(row) {
  d <- fread(row$file)
  rn <- c(chr = row$col_chr, pos = row$col_pos, ea = row$col_ea, oa = row$col_oa,
          beta = row$col_beta, se = row$col_se, p = row$col_p)
  if (!is.null(row$col_snp) && row$col_snp != "." && row$col_snp %in% names(d))
    rn <- c(rn, snp = row$col_snp)
  if (!is.null(row$col_n) && row$col_n != "." && row$col_n %in% names(d))
    rn <- c(rn, n = row$col_n)
  for (newn in names(rn)) {
    oldn <- rn[[newn]]
    if (oldn %in% names(d)) setnames(d, oldn, newn)
  }
  d[, chr := sub("^chr", "", chr)]
  if (!"n" %in% names(d)) d[, n := as.integer(row$default_n)]
  d[]
}

# Pull per-pair variant chrom/pos from the parquet pair table (tensorQTL writes
# 'variant_id' as chr_pos_ref_alt_build; parse to chr+pos).
parse_variant_id <- function(vids) {
  parts <- tstrsplit(vids, "_", fixed = TRUE)
  list(chr = sub("^chr", "", parts[[1]]), pos = as.integer(parts[[2]]),
       ref = parts[[3]], alt = parts[[4]])
}

run_one <- function(qtl_pairs, gwas_dt, trait, stratum, lbl, type, cc_ratio) {
  hit_genes <- unique(qtl_pairs[pval_nominal < p_sug, phenotype_id])
  if (!length(hit_genes)) return(NULL)
  results <- list()
  for (g in hit_genes) {
    d <- qtl_pairs[phenotype_id == g]
    pv <- parse_variant_id(d$variant_id)
    d[, c("chr","pos","ref","alt") := pv]
    chr_g <- d$chr[1]; pos_min <- min(d$pos); pos_max <- max(d$pos)

    gw <- gwas_dt[chr == chr_g & pos >= pos_min & pos <= pos_max]
    if (nrow(gw) < 20) next

    setkey(d, chr, pos); setkey(gw, chr, pos)
    m <- merge(d, gw, by = c("chr","pos"), suffixes = c(".qtl",".gwas"))
    if (!nrow(m)) next

    flip <- toupper(m$ref) == toupper(m$oa) & toupper(m$alt) == toupper(m$ea)
    same <- toupper(m$ref) == toupper(m$ea) & toupper(m$alt) == toupper(m$oa)
    keep <- flip | same
    m <- m[keep]
    if (!nrow(m)) next
    m[flip[keep], beta := -beta]

    qtl_ds <- list(
      type = "quant", snp = paste(m$chr, m$pos, sep = ":"),
      beta = m$slope, varbeta = m$slope_se^2,
      MAF = m$af, N = m$ma_samples * 2)
    gwas_ds <- list(
      type = type,
      snp = paste(m$chr, m$pos, sep = ":"),
      beta = m$beta, varbeta = m$se^2,
      MAF = ifelse(!is.na(m$af), m$af, 0.05),
      N = m$n)
    if (type == "cc") gwas_ds$s <- cc_ratio

    co <- tryCatch(coloc.abf(dataset1 = qtl_ds, dataset2 = gwas_ds),
                   error = function(e) NULL)
    if (is.null(co)) next
    pps <- co$summary
    results[[length(results) + 1]] <- data.table(
      stratum = stratum, label = lbl, trait = trait, phenotype_id = g,
      n_snps_coloc = pps["nsnps"],
      PP.H0 = pps["PP.H0.abf"], PP.H1 = pps["PP.H1.abf"], PP.H2 = pps["PP.H2.abf"],
      PP.H3 = pps["PP.H3.abf"], PP.H4 = pps["PP.H4.abf"],
      coloc_hit = (pps["PP.H4.abf"] > pp4_thr) & (pps["PP.H4.abf"] > pps["PP.H3.abf"]))
  }
  rbindlist(results, fill = TRUE)
}

big_summary <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  message("loading GWAS: ", row$trait)
  gwas_dt <- load_gwas(row)
  for (s in ok) {
    for (lbl in c("expr","psi")) {
      pairs <- load_pairs(file.path(proj, "results/06_qtl/perstratum", s, lbl))
      if (is.null(pairs)) next
      res <- run_one(pairs, gwas_dt, row$trait, s, lbl, row$type,
                     suppressWarnings(as.numeric(row$cc_ratio)))
      if (is.null(res) || !nrow(res)) next
      out_sub <- file.path(out_d, lbl); dir.create(out_sub, showWarnings = FALSE)
      fwrite(res, file.path(out_sub, sprintf("%s__%s.results.tsv.gz", s, row$trait)),
             sep = "\t")
      big_summary[[length(big_summary) + 1]] <- res
    }
  }
}
if (length(big_summary)) {
  all_res <- rbindlist(big_summary, fill = TRUE)
  fwrite(all_res, file.path(out_d, "coloc_summary.tsv"), sep = "\t")
  message("coloc hits (PP.H4 > ", pp4_thr, "): ", sum(all_res$coloc_hit, na.rm = TRUE))
}
