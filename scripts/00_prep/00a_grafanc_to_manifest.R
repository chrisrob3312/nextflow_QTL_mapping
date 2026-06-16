#!/usr/bin/env Rscript
# Map a GrafAnc output TSV (per-sample row with GD1..3 + AncGroupID + subcontinental
# scores) into the columns the pipeline expects in samples.tsv:
#   GD1, GD2, GD3, grafanc_group
# The continental label is derived from the first digit of AncGroupID:
#   1=AFR, 2=MEN, 3=EUR, 4=SAS, 5=EAS, 6=AMR, 7=OCN, 8=MIX
#
# Usage:
#   PROJ_DIR=$(pwd) Rscript scripts/00_prep/00a_grafanc_to_manifest.R \
#       <grafanc.tsv> <existing_manifest.tsv> <sample_id_col_in_grafanc> <out_manifest.tsv>

suppressPackageStartupMessages({ library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
ga_path <- args[1]; manif_path <- args[2]; ga_id_col <- args[3]; out_path <- args[4]

ga    <- fread(ga_path)
manif <- fread(manif_path)

ga[, anc_first_digit := as.integer(substr(as.character(AncGroupID), 1, 1))]
cont_map <- c(`1`="AFR", `2`="MEN", `3`="EUR", `4`="SAS",
              `5`="EAS", `6`="AMR", `7`="OCN", `8`="MIX")
ga[, grafanc_group := unname(cont_map[as.character(anc_first_digit)])]

keep <- ga[, .(vcf_id = get(ga_id_col), GD1, GD2, GD3, grafanc_group, AncGroupID)]

merged <- merge(manif, keep, by = "vcf_id", all.x = TRUE,
                suffixes = c("", ".grafanc"))
for (col in c("GD1","GD2","GD3","grafanc_group")) {
  ovr <- paste0(col, ".grafanc")
  if (ovr %in% names(merged)) {
    merged[[col]] <- merged[[ovr]]
    merged[[ovr]] <- NULL
  }
}

fwrite(merged, out_path, sep = "\t")
cat(sprintf("matched %d / %d manifest rows to GrafAnc\n",
            sum(!is.na(merged$grafanc_group)), nrow(merged)))
print(table(merged$grafanc_group, useNA = "ifany"))
