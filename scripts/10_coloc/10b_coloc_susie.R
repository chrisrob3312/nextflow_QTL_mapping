#!/usr/bin/env Rscript
# coloc.susie: SuSiE-based colocalization for loci with possible multiple causal
# variants. Uses the SuSiE fits from 09a (per-stratum) so we don't refit; pairs
# them with GWAS sumstats per locus.
#
# Output:
#   results/10_coloc_susie/<lbl>/<S>__<trait>.tsv.gz
#   results/10_coloc_susie/coloc_susie_summary.tsv

suppressPackageStartupMessages({
  library(data.table); library(arrow)
  if (!requireNamespace("coloc", quietly = TRUE))
    stop("install coloc: install.packages('coloc')")
  if (!requireNamespace("susieR", quietly = TRUE))
    stop("install susieR: install.packages('susieR')")
  library(coloc); library(susieR)
})

proj      <- Sys.getenv("PROJ_DIR")
gwas_man  <- Sys.getenv("GWAS_SUMSTATS_MANIFEST", file.path(proj, "config/gwas_sumstats.tsv"))
cis_w     <- as.integer(Sys.getenv("CIS_WINDOW_BP", "1000000"))
pp4_thr   <- as.numeric(Sys.getenv("COLOC_PP4_MIN", "0.8"))
bcft      <- Sys.getenv("BCFTOOLS", "bcftools")

if (!file.exists(gwas_man)) {
  message("no GWAS manifest; skipping coloc.susie"); quit(save="no", status=0)
}
manifest <- fread(gwas_man, comment.char = "#")

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]

load_gwas <- function(row) {
  d <- fread(row$file)
  rn <- c(chr=row$col_chr, pos=row$col_pos, ea=row$col_ea, oa=row$col_oa,
          beta=row$col_beta, se=row$col_se, p=row$col_p)
  for (newn in names(rn)) if (rn[[newn]] %in% names(d)) setnames(d, rn[[newn]], newn)
  d[, chr := sub("^chr","", chr)]
  if (!"n" %in% names(d)) d[, n := as.integer(row$default_n)]
  d[]
}

read_dosage <- function(vcf, vars) {
  ids <- tempfile(); writeLines(vars, ids)
  cmd <- sprintf("%s view -i 'ID=@%s' %s -Ou | %s query -f '%%ID[\\t%%DS]\\n'",
                 shQuote(bcft), shQuote(ids), shQuote(vcf), shQuote(bcft))
  raw <- fread(cmd = cmd, header = FALSE, sep = "\t")
  unlink(ids)
  mat <- as.matrix(raw[, -1]); rownames(mat) <- raw$V1; mat
}

out_d <- file.path(proj, "results/10_coloc_susie")
dir.create(out_d, showWarnings = FALSE, recursive = TRUE)

big <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i]
  gwas_dt <- load_gwas(row)
  for (s in ok) {
    for (lbl in c("expr","psi")) {
      susie_dir <- file.path(proj, "results/09_finemap/susie", s, lbl)
      pip_files <- list.files(susie_dir, pattern = "\\.pip\\.tsv$", full.names = TRUE)
      if (!length(pip_files)) next
      stratum_vcf <- file.path(proj, "results/06_qtl/perstratum", s, lbl, "genotypes.vcf.gz")
      if (!file.exists(stratum_vcf)) next

      pairs_dir <- file.path(proj, "results/06_qtl/perstratum", s, lbl)
      pf <- list.files(pairs_dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
      pairs <- rbindlist(lapply(pf, function(f) as.data.table(read_parquet(f))), fill = TRUE)

      for (pf_path in pip_files) {
        g <- sub("\\.pip\\.tsv$", "", basename(pf_path))
        pip_dt <- fread(pf_path)
        d <- pairs[phenotype_id == g & variant_id %in% pip_dt$variant_id]
        if (nrow(d) < 30) next
        parts <- tstrsplit(d$variant_id, "_", fixed = TRUE)
        d[, c("chr","pos","ref","alt") := list(sub("^chr","",parts[[1]]),
                                                as.integer(parts[[2]]),
                                                parts[[3]], parts[[4]])]
        gw <- gwas_dt[chr == d$chr[1] & pos >= min(d$pos) & pos <= max(d$pos)]
        if (nrow(gw) < 20) next
        m <- merge(d, gw, by = c("chr","pos"))
        flip <- toupper(m$ref)==toupper(m$oa) & toupper(m$alt)==toupper(m$ea)
        same <- toupper(m$ref)==toupper(m$ea) & toupper(m$alt)==toupper(m$oa)
        m <- m[flip | same]; if (!nrow(m)) next
        m[flip[flip|same], beta := -beta]

        G <- tryCatch(read_dosage(stratum_vcf, m$variant_id), error = function(e) NULL)
        if (is.null(G) || ncol(G) < 30) next
        G <- G[match(m$variant_id, rownames(G)), , drop = FALSE]
        R <- cor(t(G), use = "pairwise.complete.obs")

        z_qtl  <- m$slope / m$slope_se
        z_gwas <- m$beta  / m$se
        fit_q  <- tryCatch(susie_rss(z_qtl,  R, n = ncol(G), L = 10),
                           error = function(e) NULL)
        fit_gw <- tryCatch(susie_rss(z_gwas, R, n = max(m$n), L = 10),
                           error = function(e) NULL)
        if (is.null(fit_q) || is.null(fit_gw)) next

        co <- tryCatch(coloc.susie(fit_q, fit_gw), error = function(e) NULL)
        if (is.null(co) || is.null(co$summary)) next
        ss <- as.data.table(co$summary)
        ss[, c("stratum","label","trait","phenotype_id") := list(s, lbl, row$trait, g)]
        big[[length(big)+1]] <- ss
        out_sub <- file.path(out_d, lbl); dir.create(out_sub, showWarnings = FALSE)
        fwrite(ss, file.path(out_sub, sprintf("%s__%s__%s.tsv.gz", s, row$trait, g)), sep = "\t")
      }
    }
  }
}
if (length(big)) {
  all_res <- rbindlist(big, fill = TRUE)
  fwrite(all_res, file.path(out_d, "coloc_susie_summary.tsv"), sep = "\t")
  message("coloc.susie pairwise hits PP.H4>", pp4_thr, ": ",
          sum(all_res$PP.H4.abf > pp4_thr, na.rm = TRUE))
}
