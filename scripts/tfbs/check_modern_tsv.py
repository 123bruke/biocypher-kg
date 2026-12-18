#!/usr/bin/env python3
"""Check the modERN table header, field counts, coordinates and numeric values.

Report peak counts by chromosome and the number of distinct TF names.
Exit with status 1 on invalid input.

    python3 check_modern_tsv.py modern_dmel_tfbs.tsv"""

import collections
import csv
import sys

COLS = ["chr", "start", "end", "tf", "score", "signalValue", "pValue", "qValue", "peak", "file_accession", "biosample", "output_type"]


def main():
    path = sys.argv[1]
    bad, rows, tfs, chroms = collections.Counter(), 0, set(), collections.Counter()
    examples = []
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.reader(f, delimiter="\t")
        header = next(rd)
        if header != COLS:
            sys.exit(f"[ERROR] unexpected header: {header}")
        for line_no, r in enumerate(rd, start=2):
            rows += 1
            if len(r) != 12:
                bad["fields != 12"] += 1
                examples.append((line_no, "fields", len(r)))
                continue
            try:
                s, e = int(r[1]), int(r[2])
                if not s < e:
                    bad["start >= end"] += 1
                    examples.append((line_no, "start>=end", r[1], r[2]))
            except ValueError:
                bad["start/end not integers"] += 1
                examples.append((line_no, "start/end", r[1], r[2]))
            for name, idx in (("signalValue", 5), ("pValue", 6), ("qValue", 7)):
                v = r[idx]
                if "," in v:
                    bad[f"{name} has a comma"] += 1
                    examples.append((line_no, name, v))
                    continue
                try:
                    float(v)
                except ValueError:
                    bad[f"{name} not a number"] += 1
                    examples.append((line_no, name, v))
            tfs.add(r[3])
            chroms[r[0]] += 1
    print(f"rows: {rows:,} | distinct TF names: {len(tfs)} | chromosome names: " + ", ".join(f"{k}={v}" for k, v in chroms.most_common()))
    standard = {"2L", "2R", "3L", "3R", "4", "X", "Y", "MT"}
    other = {k: v for k, v in chroms.items() if k not in standard}
    if other:
        print(f"WARNING: {sum(other.values()):,} peaks on {len(other)} non-standard sequence names (scaffolds or chr-prefixed names); the parse step drops scaffolds by default")
    if bad:
        print("PROBLEMS:", dict(bad))
        print("first examples:", examples[:5])
        sys.exit(1)
    print("OK: every row has 12 fields, integer coordinates with start < end, and numeric signalValue/pValue/qValue written with a point")


if __name__ == "__main__":
    main()
