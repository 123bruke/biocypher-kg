#!/usr/bin/env python3
"""
Compare two TAD sets (same assembly) at three levels. Pure Python, no bedtools needed.

1. Base-pair overlap: bp covered by each set, intersection, union, Jaccard (intersection/union)
   after merging each set's intervals per chromosome.
2. Boundary agreement: TAD boundaries = all distinct starts and ends per chromosome.
   For each boundary of A, distance to the nearest boundary of B (and vice versa), reported as
   the fraction within each tolerance. Baseline: the same number of uniformly random positions
   per chromosome (within the span B covers on that chromosome), averaged over --shuffles runs.
3. Gene-pair co-membership (what `in_tad_with` edges encode), from the two gene-set CSVs:
   Jaccard of the sets of unordered gene pairs sharing a TAD, over all genes and restricted to
   genes assigned to a TAD in both sets.

Usage
  python3 compare_tad_sets.py \
      --bed-a wang_s2rplus_tads_dm6.bed --csv-a tad_geneset_dmel_S2Rplus_GSE101317.csv --name-a S2R+ \
      --bed-b eagen_kc167_tads_dm6.bed  --csv-b tad_geneset_dmel_Kc167_GSE89112.csv  --name-b Kc167
"""
import argparse
import bisect
import random
from collections import defaultdict
from itertools import combinations


def read_bed(path):
    iv = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            try:
                iv[f[0]].append((int(f[1]), int(f[2])))
            except (IndexError, ValueError):
                continue
    for c in iv:
        iv[c].sort()
    return iv


def merge(ivs):
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def total(ivs):
    return sum(e - s for s, e in ivs)


def intersect_bp(a, b):
    i = j = bp = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo < hi:
            bp += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return bp


def boundaries(iv):
    return {c: sorted({p for s, e in v for p in (s, e)}) for c, v in iv.items()}


def nearest(sorted_pos, x):
    k = bisect.bisect_left(sorted_pos, x)
    d = []
    if k < len(sorted_pos):
        d.append(sorted_pos[k] - x)
    if k > 0:
        d.append(x - sorted_pos[k - 1])
    return min(d) if d else None


def frac_within(query, target, tols):
    dists = [nearest(target[c], x) for c in query if c in target for x in query[c]]
    dists = [d for d in dists if d is not None]
    n = len(dists)
    return n, [sum(1 for d in dists if d <= t) / n if n else 0.0 for t in tols]


def random_like(query, target_iv, rng):
    out = {}
    for c, pos in query.items():
        if c not in target_iv:
            continue
        lo, hi = target_iv[c][0][0], max(e for _, e in target_iv[c])
        out[c] = [rng.randint(lo, hi) for _ in pos]
    return out


def read_pairs(path):
    pairs, genes = set(), set()
    with open(path) as fh:
        for row in fh:
            # skip the '#' provenance lines, blank lines and the 'tad,genelist' header
            if not row.strip() or row.startswith(("#", "tad,")):
                continue
            _, gl = row.rstrip("\n").split(",", 1)
            ids = sorted({g.split("|")[1].split(":", 1)[1] for g in gl.split(";") if g})
            genes.update(ids)
            pairs.update(combinations(ids, 2))
    return pairs, genes


def jac(x, y):
    u = len(x | y)
    return len(x & y) / u if u else 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for s in ("a", "b"):
        ap.add_argument(f"--bed-{s}", required=True)
        ap.add_argument(f"--csv-{s}")
        ap.add_argument(f"--name-{s}", default=s.upper())
    ap.add_argument("--tolerances", default="0,500,1000,2000,5000")
    ap.add_argument("--shuffles", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    tols = [int(t) for t in a.tolerances.split(",")]
    A, B = read_bed(a.bed_a), read_bed(a.bed_b)
    na, nb = a.name_a, a.name_b

    # 1. bp overlap
    cov_a = cov_b = inter = 0
    for c in set(A) | set(B):
        ma, mb = merge(A.get(c, [])), merge(B.get(c, []))
        cov_a += total(ma); cov_b += total(mb); inter += intersect_bp(ma, mb)
    union = cov_a + cov_b - inter
    print("== 1. Base-pair overlap ==")
    print(f"{na} covers {cov_a:,} bp; {nb} covers {cov_b:,} bp")
    print(f"intersection {inter:,} bp; union {union:,} bp; Jaccard {inter / union:.3f}")
    print(f"share of {na} bp inside {nb}: {inter / cov_a:.3f}; share of {nb} bp inside {na}: {inter / cov_b:.3f}")

    # 2. boundaries
    bA, bB = boundaries(A), boundaries(B)
    rng = random.Random(a.seed)
    print("\n== 2. Boundary agreement (fraction within tolerance, bp) ==")
    print("tolerance:            " + "  ".join(f"{t:>7}" for t in tols))
    for qn, q, tn, t, tiv in ((na, bA, nb, bB, B), (nb, bB, na, bA, A)):
        n, obs = frac_within(q, t, tols)
        base = [0.0] * len(tols)
        for _ in range(a.shuffles):
            _, r = frac_within(random_like(q, tiv, rng), t, tols)
            base = [x + y / a.shuffles for x, y in zip(base, r)]
        print(f"{qn}->{tn} (n={n})".ljust(22) + "  ".join(f"{x:7.3f}" for x in obs))
        print(f"  random baseline".ljust(22) + "  ".join(f"{x:7.3f}" for x in base))

    # 3. gene pairs
    if a.csv_a and a.csv_b:
        pA, gA = read_pairs(a.csv_a)
        pB, gB = read_pairs(a.csv_b)
        both = gA & gB
        rA = {p for p in pA if p[0] in both and p[1] in both}
        rB = {p for p in pB if p[0] in both and p[1] in both}
        print("\n== 3. Gene pairs sharing a TAD ==")
        print(f"{na}: {len(pA):,} pairs over {len(gA):,} genes; {nb}: {len(pB):,} pairs over {len(gB):,} genes")
        print(f"all genes:              shared {len(pA & pB):,}; Jaccard {jac(pA, pB):.3f}")
        print(f"genes in both ({len(both):,}): shared {len(rA & rB):,}; Jaccard {jac(rA, rB):.3f}; "
              f"{na} pairs also in {nb}: {len(rA & rB) / len(rA) if rA else 0:.3f}; "
              f"{nb} pairs also in {na}: {len(rA & rB) / len(rB) if rB else 0:.3f}")


if __name__ == "__main__":
    main()
