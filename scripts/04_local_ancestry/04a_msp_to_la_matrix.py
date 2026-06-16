#!/usr/bin/env python3
"""Convert RFMix2 .msp.tsv to a per-variant local-ancestry matrix aligned to the
QC'd VCF, plus Tractor-style ancestry-deconvoluted dosage matrices.

For each variant at position p on chrom c, and each sample s with haplotypes (h1,h2),
look up the MSP block covering p and emit:
  LA_hap1[v, s], LA_hap2[v, s]  (integer ancestry labels, 0..K-1)
  DOS_anc_k[v, s] = sum over haplotypes h of (alt allele on h) * (ancestry of h == k)
  N_anc_k[v, s]   = sum over haplotypes h of (ancestry of h == k)

Outputs HDF5 with datasets:
  /variants  (chrom, pos, id)
  /samples   (sample_id)
  /ancestry_labels  (label per index)
  /la_hap1   (V x N int8)
  /la_hap2   (V x N int8)
  /dos_anc_<k>  (V x N int8) for each ancestry k
  /n_anc_<k>    (V x N int8) for each ancestry k

Requires the input VCF to be PHASED.
"""

import argparse, os, sys
import numpy as np
import h5py
import pysam


def load_msp(path):
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#Subpopulation"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                break
        rows = []
        for line in fh:
            rows.append(line.rstrip("\n").split("\t"))
    fixed = ["chm", "spos", "epos", "sgpos", "egpos", "n_snps"]
    sample_hap_cols = header[len(fixed):]
    return header, fixed, sample_hap_cols, rows


def build_block_index(rows):
    # chrom -> sorted list of (start, end, row_idx)
    idx = {}
    for i, r in enumerate(rows):
        chrom = r[0].lstrip("chr")
        idx.setdefault(chrom, []).append((int(r[1]), int(r[2]), i))
    for c in idx:
        idx[c].sort()
    return idx


def find_block(idx, chrom, pos):
    chrom = chrom.lstrip("chr")
    blocks = idx.get(chrom)
    if blocks is None:
        return None
    lo, hi = 0, len(blocks) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        s, e, ri = blocks[mid]
        if pos < s: hi = mid - 1
        elif pos > e: lo = mid + 1
        else: return ri
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--msp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ancestry-labels", required=True,
                    help="comma-separated ancestry labels matching MSP integer codes (0,1,...)")
    args = ap.parse_args()

    labels = args.ancestry_labels.split(",")
    K = len(labels)

    header, fixed, sample_hap_cols, rows = load_msp(args.msp)
    block_idx = build_block_index(rows)

    msp_samples = []
    seen = set()
    for c in sample_hap_cols:
        s = c.rsplit(".", 1)[0]
        if s not in seen:
            seen.add(s); msp_samples.append(s)
    hap_col_idx = {}
    for j, c in enumerate(sample_hap_cols):
        s, h = c.rsplit(".", 1)
        hap_col_idx[(s, int(h))] = len(fixed) + j

    vcf = pysam.VariantFile(args.vcf)
    vcf_samples = list(vcf.header.samples)
    common = [s for s in vcf_samples if s in seen]
    if not common:
        sys.exit("no overlapping samples between VCF and MSP")
    sample_to_vcf_idx = {s: vcf_samples.index(s) for s in common}

    variants = []
    la1_rows, la2_rows = [], []
    dos_rows = [[] for _ in range(K)]
    n_rows   = [[] for _ in range(K)]

    for rec in vcf.fetch():
        ri = find_block(block_idx, rec.chrom, rec.pos)
        if ri is None: continue
        row = rows[ri]
        la1 = np.zeros(len(common), dtype=np.int8)
        la2 = np.zeros(len(common), dtype=np.int8)
        dos = np.zeros((K, len(common)), dtype=np.int8)
        ncnt = np.zeros((K, len(common)), dtype=np.int8)

        for si, s in enumerate(common):
            a1 = int(row[hap_col_idx[(s, 0)]])
            a2 = int(row[hap_col_idx[(s, 1)]])
            la1[si] = a1; la2[si] = a2
            gt = rec.samples[s].get("GT", (None, None))
            if gt is None or gt[0] is None or gt[1] is None: continue
            g1, g2 = gt
            if 0 <= a1 < K:
                ncnt[a1, si] += 1
                if g1 == 1: dos[a1, si] += 1
            if 0 <= a2 < K:
                ncnt[a2, si] += 1
                if g2 == 1: dos[a2, si] += 1

        variants.append((rec.chrom, rec.pos, rec.id or f"{rec.chrom}:{rec.pos}"))
        la1_rows.append(la1); la2_rows.append(la2)
        for k in range(K):
            dos_rows[k].append(dos[k]); n_rows[k].append(ncnt[k])

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with h5py.File(args.out, "w") as h:
        dt = h5py.string_dtype("utf-8")
        h.create_dataset("samples", data=np.array(common, dtype=object), dtype=dt)
        h.create_dataset("ancestry_labels", data=np.array(labels, dtype=object), dtype=dt)
        v_arr = np.array(variants, dtype=object)
        h.create_dataset("variants/chrom", data=v_arr[:, 0].astype(str), dtype=dt)
        h.create_dataset("variants/pos",   data=v_arr[:, 1].astype(np.int64))
        h.create_dataset("variants/id",    data=v_arr[:, 2].astype(str), dtype=dt)
        h.create_dataset("la_hap1", data=np.vstack(la1_rows))
        h.create_dataset("la_hap2", data=np.vstack(la2_rows))
        for k, lab in enumerate(labels):
            h.create_dataset(f"dos_anc_{lab}", data=np.vstack(dos_rows[k]))
            h.create_dataset(f"n_anc_{lab}",   data=np.vstack(n_rows[k]))
    print(f"wrote {args.out}: {len(variants)} variants x {len(common)} samples, K={K}")


if __name__ == "__main__":
    main()
