#!/usr/bin/env python3
"""
Summary statistics of a MotifDiff .diff matrix (rows = variants, columns = motifs).
Works for the human file (HOCOMOCO names such as 'AHR_HUMAN.H11MO.0.B') and for the dmel
file (JASPAR names such as 'MA0010.1 br' or 'MA0534.1 EcR::usp').

For each threshold it reports the share of cells at or above it, the average number of motifs
and of TFs per variant, where TFs are counted the way the adapters choose a motif per gene
(best |score| per TF), and the estimated number of edges for the whole file.

Usage:
  python3 diff_stats.py FILE.diff [--max-rows 200000] [--total-rows N]
  --max-rows   read only the first N data rows (default 200000; 0 = the whole file)
  --total-rows total number of data rows of the file, to scale the estimate (default: `wc -l` - 1)
"""
import argparse, collections, subprocess, sys
import numpy as np
import pandas as pd

THRESHOLDS = (1e-3, 1e-2, 5e-2, 1e-1)


def tf_symbols(col):
    """Names of the TFs a column stands for. Human: text before '_HUMAN'. dmel: after the first space, split on '::'."""
    if "_HUMAN" in col:
        return [col.split("_HUMAN")[0]]
    if " " in col:
        return [p for p in col.split(" ", 1)[1].split("::") if p]
    return [col]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--max-rows", type=int, default=200000)
    ap.add_argument("--total-rows", type=int, default=None)
    a = ap.parse_args()

    total = a.total_rows
    if total is None:
        out = subprocess.run(["wc", "-l", a.path], capture_output=True, text=True).stdout.split()
        total = int(out[0]) - 1
    header = pd.read_csv(a.path, sep="\t", nrows=0, index_col=0)
    cols = list(header.columns)
    sym_cols = collections.defaultdict(list)
    for j, c in enumerate(cols):
        for s in tf_symbols(c):
            sym_cols[s].append(j)
    syms = list(sym_cols)
    print(f"file rows (data): {total:,} | motif columns: {len(cols)} | distinct TFs: {len(syms)}")
    print("first columns:", cols[:3])

    n = 0
    cells = {t: 0 for t in THRESHOLDS}
    motifs_pv = {t: 0 for t in THRESHOLDS}
    tfs_pv = {t: 0 for t in THRESHOLDS}
    motif_hits = np.zeros(len(cols), dtype=np.int64)
    gain = loss = 0
    ids = []
    done = False
    for chunk in pd.read_csv(a.path, sep="\t", index_col=0, chunksize=20000):
        if a.max_rows and n + len(chunk) > a.max_rows:
            chunk = chunk.iloc[: a.max_rows - n]
            done = True
        X = chunk.values.astype(np.float32)
        A = np.abs(X)
        best = np.stack([A[:, sym_cols[s]].max(axis=1) for s in syms], axis=1)
        for t in THRESHOLDS:
            m = A >= t
            cells[t] += int(m.sum())
            motifs_pv[t] += int(m.sum())
            tfs_pv[t] += int((best >= t).sum())
        motif_hits += (A >= 1e-3).sum(axis=0)
        P = A >= 1e-3
        gain += int((X[P] > 0).sum()); loss += int((X[P] < 0).sum())
        ids.append(chunk.index.values)
        n += len(chunk)
        print(f"  read {n:,} rows", end="\r", file=sys.stderr)
        if done:
            break
    print(" " * 40, file=sys.stderr)
    ids = np.concatenate(ids)
    print(f"\nrows analysed: {n:,} ({100*n/total:.1f}% of the file) | duplicated variant ids among them: {n - len(set(ids)):,}")
    print(f"\n{'threshold':>9} {'cells >= t':>11} {'motifs/variant':>15} {'TFs/variant':>12} {'estimated edges, whole file':>30}")
    for t in THRESHOLDS:
        tv = tfs_pv[t] / n
        print(f"{t:>9g} {100*cells[t]/(n*len(cols)):>10.2f}% {motifs_pv[t]/n:>15.1f} {tv:>12.1f} {tv*total/1e6:>26.1f} M")
    print(f"\nat 1e-3: gain {100*gain/max(gain+loss,1):.1f}% | loss {100*loss/max(gain+loss,1):.1f}%")
    o = np.argsort(motif_hits)[::-1]
    tot_hits = motif_hits.sum()
    print("motifs passing 1e-3 most often (share of variants):",
          [(cols[j], round(float(motif_hits[j]) / n, 2)) for j in o[:4]])
    for k in (10, 50):
        print(f"top {k} motifs = {100*motif_hits[o[:k]].sum()/max(tot_hits,1):.1f}% of the cells >= 1e-3")
    print("motifs that never reach 1e-3:", int((motif_hits == 0).sum()), "of", len(cols))
    print("\nNote: the estimate counts TFs, not genes that the adapter can map. The human adapter drops TF names it cannot map to an Ensembl ID.")


if __name__ == "__main__":
    main()
