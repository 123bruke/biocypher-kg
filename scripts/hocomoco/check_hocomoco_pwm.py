#!/usr/bin/env python3
"""
Checks a HOCOMOCO .pwm directory against its annotation file, for every model.

  python3 check_hocomoco_pwm.py --pwm-dir input/hsa/hocomoco/pwm \
      --annotation input/hsa/hocomoco/HOCOMOCOv11_core_annotation_HUMAN_mono.tsv

Reports: files vs annotation models (matching names), positions per file vs the annotation's
'Model length', whether every row satisfies sum(0.25*exp(w)) = 1 (natural-log odds against a uniform
0.25 background), non-finite or malformed rows, the weight range, and how low the implied probabilities go.
"""
import argparse, csv, glob, math, os, statistics


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pwm-dir", required=True)
    ap.add_argument("--annotation", required=True)
    a = ap.parse_args()

    ann = {}
    with open(a.annotation) as f:
        rd = csv.reader(f, delimiter="\t")
        next(rd)
        for r in rd:
            ann[r[0].strip()] = (r[1].strip(), int(r[2]))
    files = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(a.pwm_dir, "*.pwm"))}
    print(f"annotation models: {len(ann)} | .pwm files: {len(files)} | distinct TF names in annotation: {len({v[0] for v in ann.values()})}")
    print(f"files without an annotation row: {len(set(files)-set(ann))} {sorted(set(files)-set(ann))[:3]}")
    print(f"annotation models without a file: {len(set(ann)-set(files))} {sorted(set(ann)-set(files))[:3]}")

    positions = bad_rows = nonfinite = len_mismatch = 0
    worst = (0.0, None)
    wmin, wmax = 1e9, -1e9
    floors = []                      # smallest implied probability of each motif
    n_dev = 0
    for name, path in sorted(files.items()):
        lines = open(path).read().strip().split("\n")
        rows = []
        for ln in lines[1:]:
            parts = ln.split("\t")
            try:
                vals = [float(x) for x in parts]
            except ValueError:
                bad_rows += 1; continue
            if len(vals) != 4:
                bad_rows += 1; continue
            rows.append(vals)
        positions += len(rows)
        if name in ann and ann[name][1] != len(rows):
            len_mismatch += 1
        qmin = 1.0
        for r in rows:
            if not all(math.isfinite(x) for x in r):
                nonfinite += 1; continue
            q = [0.25 * math.exp(x) for x in r]
            dev = abs(sum(q) - 1)
            if dev > 1e-9: n_dev += 1
            if dev > worst[0]: worst = (dev, name)
            wmin, wmax = min(wmin, min(r)), max(wmax, max(r))
            qmin = min(qmin, min(q))
        floors.append(qmin)
    print(f"\npositions: {positions} | malformed rows: {bad_rows} | rows with non-finite values: {nonfinite} | files whose length differs from 'Model length': {len_mismatch}")
    print(f"rows with |sum(0.25*exp(w)) - 1| > 1e-9: {n_dev} | largest deviation: {worst[0]:.2e} ({worst[1]})")
    print(f"weight range: {wmin:.2f} to {wmax:.2f}")
    if floors:
        qs = sorted(floors)
        pick = lambda p: qs[min(len(qs) - 1, int(p * len(qs)))]
        print(f"smallest implied probability per motif: min {qs[0]:.5f} | 10% {pick(0.1):.5f} | median {statistics.median(qs):.5f} | 90% {pick(0.9):.5f} | max {qs[-1]:.5f}")
        print(f"(a weight of ln(q/0.25): q={qs[0]:.5f} -> {math.log(qs[0]/0.25):.2f}; median floor -> {math.log(statistics.median(qs)/0.25):.2f})")


if __name__ == "__main__":
    main()
