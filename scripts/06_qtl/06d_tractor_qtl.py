#!/usr/bin/env python3
"""Tractor-encoded cis-QTL: regress phenotype on ancestry-deconvoluted dosages.

Model per variant-phenotype pair (k = K ancestries):
    Y ~ G_anc_0 + G_anc_1 + ... + G_anc_{K-1}
        + n_anc_0 + n_anc_1 + ... + n_anc_{K-2}   (LA covariates; drop one as ref)
        + covariates

Each ancestry's beta is the per-ancestry-background allelic effect on the
phenotype, conditional on local-ancestry haplotype counts and global covariates.

Inputs (read from results/ subtree by default):
    --la-h5     results/04_local_ancestry/la_dosage.h5
    --pheno-bed results/05_phenotypes/expression.bed.gz (or psi.bed.gz)
    --cov       results/03_covariates/covariates_primary_expr.tsv
    --include   sample-id list restricting to admixed subset (optional)
    --cis-window 1000000
    --mode      2way | 3way   (selects how many ancestries to fit; uses the
                               two/three most prevalent in the included subset)
    --out       output TSV (gzip if endswith .gz)

Output columns:
    phenotype_id, variant_id, chrom, pos, n_used,
    beta_anc_<lab>, se_anc_<lab>, p_anc_<lab>   for each ancestry,
    p_joint    (LRT vs covariates-only)
"""

import argparse, gzip, sys
import numpy as np
import pandas as pd
import h5py
from scipy import stats


def open_w(path):
    return gzip.open(path, "wt") if path.endswith(".gz") else open(path, "w")


def lin_reg(X, y):
    # OLS via normal equations; returns (beta, se, p) for every column of X.
    # X assumed full column rank; mask non-finite rows beforehand.
    XtX = X.T @ X
    try:
        XtX_inv = np.linalg.inv(XtX)
    except np.linalg.LinAlgError:
        return None
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    n, p = X.shape
    if n <= p: return None
    sigma2 = (resid @ resid) / (n - p)
    se = np.sqrt(np.diag(XtX_inv) * sigma2)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = beta / se
        pv = 2 * stats.t.sf(np.abs(t), df=n - p)
    return beta, se, pv, resid @ resid, n, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--la-h5", required=True)
    ap.add_argument("--pheno-bed", required=True)
    ap.add_argument("--cov", required=True)
    ap.add_argument("--include", default=None)
    ap.add_argument("--cis-window", type=int, default=1_000_000)
    ap.add_argument("--mode", choices=["2way", "3way"], default="2way")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    h = h5py.File(args.la_h5, "r")
    labels  = [s.decode() if isinstance(s, bytes) else s for s in h["ancestry_labels"][:]]
    h_samps = [s.decode() if isinstance(s, bytes) else s for s in h["samples"][:]]
    chrom = h["variants/chrom"][:].astype(str)
    pos   = h["variants/pos"][:].astype(np.int64)
    vid   = h["variants/id"][:].astype(str)

    pheno = pd.read_csv(args.pheno_bed, sep="\t")
    pheno_id_col = pheno.columns[3]
    p_samps = list(pheno.columns[4:])

    cov = pd.read_csv(args.cov, sep="\t", index_col=0)  # rows=cov, cols=samples
    c_samps = list(cov.columns)

    include = None
    if args.include:
        include = set(open(args.include).read().split())

    samples = [s for s in h_samps if s in p_samps and s in c_samps and
               (include is None or s in include)]
    if len(samples) < 30:
        sys.exit(f"only {len(samples)} samples after intersection; aborting")
    s_idx_h = np.array([h_samps.index(s) for s in samples])

    # pick top-K ancestries by haplotype prevalence in the included subset
    K = 2 if args.mode == "2way" else 3
    prev = {lab: h[f"n_anc_{lab}"][:, s_idx_h].sum() for lab in labels}
    use_labels = sorted(prev, key=prev.get, reverse=True)[:K]
    print(f"ancestries fit: {use_labels} (haplotype counts: {[prev[l] for l in use_labels]})",
          file=sys.stderr)

    G  = {lab: h[f"dos_anc_{lab}"][:, s_idx_h].astype(np.float32) for lab in use_labels}
    NH = {lab: h[f"n_anc_{lab}"][:, s_idx_h].astype(np.float32)   for lab in use_labels}

    C = cov[samples].T.values.astype(np.float64)   # n_samp x n_cov
    Y = pheno.set_index(pheno_id_col)[samples].T   # n_samp x n_pheno
    pheno_chrom = pheno.iloc[:, 0].astype(str).values
    pheno_pos   = pheno.iloc[:, 2].astype(np.int64).values
    pheno_ids   = pheno[pheno_id_col].astype(str).values

    out = open_w(args.out)
    hdr = ["phenotype_id","variant_id","chrom","pos","n_used"]
    for lab in use_labels: hdr += [f"beta_anc_{lab}", f"se_anc_{lab}", f"p_anc_{lab}"]
    hdr += ["p_joint"]
    out.write("\t".join(hdr) + "\n")

    intercept = np.ones((len(samples), 1), dtype=np.float64)

    for pi, pid in enumerate(pheno_ids):
        pchr, ppos = pheno_chrom[pi], pheno_pos[pi]
        in_cis = (chrom == pchr) & (np.abs(pos - ppos) <= args.cis_window)
        if not in_cis.any(): continue
        y_full = Y[pid].values.astype(np.float64)

        cis_idx = np.where(in_cis)[0]
        for vi in cis_idx:
            g_cols = [G[lab][vi]    for lab in use_labels]
            n_cols = [NH[lab][vi] for lab in use_labels[:-1]]  # drop last as ref
            mat = np.column_stack([intercept, *g_cols, *n_cols, C])
            mask = np.isfinite(y_full) & np.all(np.isfinite(mat), axis=1)
            if mask.sum() < mat.shape[1] + 5: continue
            X = mat[mask]; y = y_full[mask]

            res = lin_reg(X, y)
            if res is None: continue
            beta, se, pv, rss_full, n, p = res

            X0 = np.column_stack([intercept[mask], C[mask]])
            res0 = lin_reg(X0, y)
            if res0 is None: continue
            _, _, _, rss_null, _, p0 = res0
            df1 = p - p0
            df2 = n - p
            f_stat = ((rss_null - rss_full)/df1) / (rss_full/df2)
            p_joint = stats.f.sf(f_stat, df1, df2) if df1 > 0 else float("nan")

            row = [pid, vid[vi], chrom[vi], str(pos[vi]), str(int(mask.sum()))]
            for k in range(K):
                bidx = 1 + k
                row += [f"{beta[bidx]:.6g}", f"{se[bidx]:.6g}", f"{pv[bidx]:.6g}"]
            row += [f"{p_joint:.6g}"]
            out.write("\t".join(row) + "\n")

    out.close()
    print(f"wrote {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
