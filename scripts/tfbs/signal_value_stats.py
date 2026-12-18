#!/usr/bin/env python3
"""Summarize modERN signalValue quantiles, magnitude bands and per-file variation.

    python3 signal_value_stats.py modern_dmel_tfbs.tsv"""

import collections
import csv
import math
import sys


def q(sorted_vals, p):
    i = min(len(sorted_vals) - 1, int(p * len(sorted_vals)))
    return sorted_vals[i]


def main():
    path = sys.argv[1]
    vals, per = [], collections.defaultdict(list)
    with open(path, newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            v = float(r["signalValue"])
            vals.append(v)
            per[r["file_accession"]].append(v)
    vals.sort()
    n = len(vals)
    print(f"peaks: {n:,} | experiments: {len(per)}")
    print(f"min {vals[0]:.6g} | max {vals[-1]:.6g}")
    print("quantiles: " + " | ".join(f"{int(p*1000)/10:g}%: {q(vals,p):.6g}" for p in (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 0.999)))
    bands = [(0, 10), (10, 100), (100, 1000), (1000, 1e4), (1e4, 1e5), (1e5, float("inf"))]
    print("\npeaks per band of signalValue:")
    for lo, hi in bands:
        c = sum(1 for v in vals if lo <= v < hi)
        label = f"[{lo:g}, {hi:g})" if hi != float("inf") else f"[{lo:g}, inf)"
        print(f"  {label:>14}: {c:>9,}  ({100*c/n:5.2f}%)")
    meds, maxs = [], []
    for acc, vs in per.items():
        vs.sort()
        meds.append(vs[len(vs) // 2])
        maxs.append(vs[-1])
    meds.sort()
    maxs.sort()
    print("\nper experiment (one value per experiment):")
    print(f"  median of the experiment's peaks: min {meds[0]:.6g} | 25% {q(meds,.25):.6g} | median {q(meds,.5):.6g} | 75% {q(meds,.75):.6g} | max {meds[-1]:.6g}")
    print(f"  maximum of the experiment's peaks: min {maxs[0]:.6g} | 25% {q(maxs,.25):.6g} | median {q(maxs,.5):.6g} | 75% {q(maxs,.75):.6g} | max {maxs[-1]:.6g}")
    print(f"  experiments whose maximum exceeds 1000: {sum(1 for m in maxs if m > 1000)} of {len(maxs)}")
    print(f"  ratio between the highest and the lowest experiment median: {meds[-1]/meds[0]:.1f}x")
    print(f"  log10 spread of all values: {math.log10(vals[-1]/vals[0]):.2f} orders of magnitude")


if __name__ == "__main__":
    main()
