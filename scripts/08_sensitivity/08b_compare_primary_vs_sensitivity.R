#!/usr/bin/env Rscript
# Compare primary (no subtype) vs sensitivity (with subtype) cis-QTL betas
# for each stratum-phenotype-pheno-variant. Classify each significant primary
# pair as:
#   robust                : |Δβ|/|β_primary| < 0.20 AND sign preserved
#   subtype_attenuated    : β_primary significant but β_sensitivity not (or much smaller);
#                           candidate subtype-mediated germline effect
#   subtype_amplified     : β grows substantially when subtype factor included
#                           (subtype was a confounder masking a direct effect)
#   sign_flipped          : sign of beta flips between models (rare; flag for review)
#
# Inputs : results/06_qtl/perstratum/<S>/<expr|psi>/...cis_qtl_pairs.<chr>.parquet
#          results/08_sensitivity/perstratum/<S>/<expr|psi>/...cis_qtl_pairs.<chr>.parquet
# Output : results/08_sensitivity/comparison/<S>_<expr|psi>.classified.tsv.gz
#
# Significance gate: primary nominal p < 1e-5 (suggestive, per user's threshold)
# OR primary lfsr/q-value < 0.05 if available downstream.

suppressPackageStartupMessages({
  library(data.table); library(arrow)
})

proj  <- Sys.getenv("PROJ_DIR")
p_sug <- as.numeric(Sys.getenv("SUGGESTIVE_P", "1e-5"))
delta_robust <- 0.20

status <- fread(file.path(proj, "results/01_harmonize/stratum_status.tsv"))
ok     <- status[status == "ok", stratum]
out_d  <- file.path(proj, "results/08_sensitivity/comparison")
dir.create(out_d, showWarnings = FALSE, recursive = TRUE)

load_pairs <- function(dir) {
  fs <- list.files(dir, pattern = "cis_qtl_pairs.*parquet$", full.names = TRUE)
  if (!length(fs)) return(NULL)
  rbindlist(lapply(fs, function(f) as.data.table(read_parquet(f))), fill = TRUE)
}

classify <- function(df) {
  df[, delta := slope_sens - slope_primary]
  df[, rel_delta := ifelse(abs(slope_primary) > 0,
                           abs(delta) / abs(slope_primary), NA_real_)]
  df[, sign_match := sign(slope_primary) == sign(slope_sens)]
  df[, class := fifelse(
       !sign_match, "sign_flipped",
       fifelse(pval_nominal_sens > 0.05 & pval_nominal_primary < p_sug, "subtype_attenuated",
       fifelse(abs(slope_sens) > 1.25 * abs(slope_primary) & rel_delta > 0.25, "subtype_amplified",
       fifelse(!is.na(rel_delta) & rel_delta < delta_robust, "robust", "intermediate"))))]
  df[]
}

for (s in ok) {
  for (lbl in c("expr","psi")) {
    p_dir <- file.path(proj, "results/06_qtl/perstratum", s, lbl)
    s_dir <- file.path(proj, "results/08_sensitivity/perstratum", s, lbl)
    p <- load_pairs(p_dir); q <- load_pairs(s_dir)
    if (is.null(p) || is.null(q)) next
    setnames(p, c("slope","slope_se","pval_nominal"),
                c("slope_primary","slope_se_primary","pval_nominal_primary"))
    setnames(q, c("slope","slope_se","pval_nominal"),
                c("slope_sens","slope_se_sens","pval_nominal_sens"))
    keys <- intersect(c("phenotype_id","variant_id"), names(p))
    m <- merge(p[pval_nominal_primary < p_sug],
               q[, c(keys, "slope_sens","slope_se_sens","pval_nominal_sens"), with = FALSE],
               by = keys)
    if (!nrow(m)) next
    m <- classify(m)
    fwrite(m, file.path(out_d, sprintf("%s_%s.classified.tsv.gz", s, lbl)), sep = "\t")
    message(sprintf("[%s/%s] n=%d  attenuated=%d amplified=%d sign_flipped=%d robust=%d",
                    s, lbl, nrow(m),
                    sum(m$class == "subtype_attenuated"),
                    sum(m$class == "subtype_amplified"),
                    sum(m$class == "sign_flipped"),
                    sum(m$class == "robust")))
  }
}
