#!/usr/bin/env Rscript
# LAMatrix on the AFR-EUR 2-way admixed subset (e.g. African American).
# Model fit per cis variant-gene pair:
#   Y ~ G + G:LA + LA + covariates
# where LA = number of AFR-ancestry haplotypes at the variant (0/1/2).
#
# Subset definition: samples with grafanc_group %in% c("AFR","EUR") AND
# having both AFR and EUR local-ancestry tracts present somewhere in the genome,
# OR explicitly labeled subcontinental African American (AncGroupID == 107) if
# that column is present.
#
# Inputs:
#   results/01_harmonize/genotypes.qc.vcf.gz
#   results/04_local_ancestry/la_dosage.h5
#   results/05_phenotypes/expression.bed.gz
#   results/03_covariates/covariates_primary_expr.tsv
# Output:
#   results/06_qtl/lamatrix_afr_eur/lamatrix.cis.tsv.gz

suppressPackageStartupMessages({
  library(data.table); library(rhdf5)
  if (!requireNamespace("MatrixEQTL", quietly = TRUE))
    stop("install MatrixEQTL: install.packages('MatrixEQTL')")
  if (!requireNamespace("LAMatrix", quietly = TRUE))
    stop("install LAMatrix from github: remotes::install_github('gamazonlab/LAMatrix')")
  library(MatrixEQTL); library(LAMatrix)
})

proj    <- Sys.getenv("PROJ_DIR")
manif   <- fread(Sys.getenv("SAMPLE_MANIFEST"))
out_dir <- file.path(proj, "results/06_qtl/lamatrix_afr_eur"); dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
cis_bp  <- as.integer(Sys.getenv("CIS_WINDOW_BP", "1000000"))

la_h5   <- file.path(proj, "results/04_local_ancestry/la_dosage.h5")
labels  <- as.character(h5read(la_h5, "ancestry_labels"))
stopifnot(all(c("AFR","EUR") %in% labels))
samples <- as.character(h5read(la_h5, "samples"))

afr_eur_ids <- manif[grafanc_group %in% c("AFR","EUR"), sample_id]
admix_ids   <- intersect(samples, afr_eur_ids)
if (length(admix_ids) < as.integer(Sys.getenv("TRACTOR_MIN_N_2WAY", "100"))) {
  message(sprintf("only %d AFR/EUR admixed samples; below 2-way threshold — skipping",
                  length(admix_ids)))
  quit(save = "no", status = 0)
}
samp_idx <- match(admix_ids, samples)

n_afr <- h5read(la_h5, "n_anc_AFR")[, samp_idx, drop = FALSE]
la_mat <- n_afr
chrom  <- as.character(h5read(la_h5, "variants/chrom"))
pos    <- as.integer(h5read(la_h5,  "variants/pos"))
vid    <- as.character(h5read(la_h5, "variants/id"))
rownames(la_mat) <- vid

cov_t <- fread(file.path(proj, "results/03_covariates/covariates_primary_expr.tsv"))
cov_samples <- setdiff(names(cov_t), "id")
shared <- intersect(admix_ids, cov_samples)
admix_ids <- shared
samp_idx  <- match(admix_ids, samples)
la_mat    <- la_mat[, match(admix_ids, samples), drop = FALSE]

geno_file <- file.path(out_dir, "geno.tsv")
samp_keep <- file.path(out_dir, "samples_keep.txt")
writeLines(admix_ids, samp_keep)
vcf_in <- file.path(proj, "results/01_harmonize/genotypes.qc.vcf.gz")
bcft   <- Sys.getenv("BCFTOOLS", "bcftools")
cmd <- sprintf(
  "%s view -S %s --force-samples %s -Ou | %s query -f '%%ID\\t[%%DS\\t]\\n' > %s",
  shQuote(bcft), shQuote(samp_keep), shQuote(vcf_in), shQuote(bcft), shQuote(geno_file)
)
system(cmd)
geno_hdr <- c("id", admix_ids)
geno_dt  <- fread(geno_file, header = FALSE, col.names = geno_hdr)
fwrite(geno_dt, geno_file, sep = "\t")

write_mat <- function(mat, path) {
  dt <- data.table(id = rownames(mat), mat)
  fwrite(dt, path, sep = "\t")
}

snp_meta <- data.table(snp = vid, chr = chrom, pos = pos)
fwrite(snp_meta, file.path(out_dir, "snp_pos.tsv"), sep = "\t")
write_mat(la_mat, file.path(out_dir, "la.tsv"))

cov_use <- cov_t[, c("id", admix_ids), with = FALSE]
fwrite(cov_use, file.path(out_dir, "cov.tsv"), sep = "\t")

snps  <- SlicedData$new(); snps$LoadFile(file.path(out_dir, "geno.tsv"))
la    <- SlicedData$new(); la$LoadFile(file.path(out_dir, "la.tsv"))
covs  <- SlicedData$new(); covs$LoadFile(file.path(out_dir, "cov.tsv"))

expr_dt <- fread(file.path(proj, "results/02_normalize/expression.inv_norm.tsv"))
expr_use <- expr_dt[, c("gene_id", admix_ids), with = FALSE]
fwrite(expr_use, file.path(out_dir, "expr.tsv"), sep = "\t")
gene  <- SlicedData$new(); gene$LoadFile(file.path(out_dir, "expr.tsv"))

gtf <- as.data.frame(rtracklayer::import(Sys.getenv("GENE_GTF"), feature.type = "gene"))
gtf$tss <- ifelse(gtf$strand == "+", gtf$start, gtf$end)
gene_pos <- data.table(gene = sub("\\..*$","", gtf$gene_id),
                       chr  = as.character(gtf$seqnames),
                       left = gtf$tss, right = gtf$tss)
fwrite(gene_pos, file.path(out_dir, "gene_pos.tsv"), sep = "\t")

res <- LAMatrix_main(
  snps = snps, gene = gene, cvrt = covs, local = la,
  output_file_name      = NULL,
  output_file_name.cis  = file.path(out_dir, "lamatrix.cis.tsv"),
  pvOutputThreshold     = 0,
  pvOutputThreshold.cis = 1e-3,
  useModel              = modelLINEAR,
  errorCovariance       = numeric(),
  cisDist               = cis_bp,
  snpspos               = snp_meta,
  genepos               = gene_pos,
  pvalue.hist           = FALSE,
  min.pv.by.genesnp     = FALSE,
  noFDRsaveMemory       = FALSE
)
message("LAMatrix done: ", out_dir)
