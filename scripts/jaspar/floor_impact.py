#!/usr/bin/env python3
"""
How much does min_probability (the floor) change the JASPAR-derived PWMs?

  python3 floor_impact.py dmel_jaspar_v4.meme [--floor 0.001]

For every motif with nsites > 0 it applies the HOCOMOCO/MACRO-APE conversion used by JasparMotifAdapter,
q = (p*W + a*0.25)/(W + a) with a = ln(max(W, 2)), and counts the cells (position x base) with q < floor,
i.e. the cells the floor would change. It also reports the lowest weight with and without the floor.
"""
import argparse, math, re

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("meme")
    ap.add_argument("--floor", type=float, default=0.001)
    a = ap.parse_args()

    motifs, name, nsites, rows = [], None, 0, []
    def flush():
        if name is not None and rows:
            motifs.append((name, nsites, rows))
    with open(a.meme) as f:
        for line in f:
            if line.startswith("MOTIF "):
                flush(); name, nsites, rows = line[6:].strip(), 0, []
            elif name is not None and line.startswith("letter-probability matrix"):
                m = re.search(r"nsites=\s*(\d+)", line); nsites = int(m.group(1)) if m else 0
            elif name is not None:
                p = line.split()
                if len(p) == 4:
                    try: rows.append([float(x) for x in p])
                    except ValueError: pass
    flush()

    tot_cells = clamped_cells = affected = used = 0
    low_no, low_with = 0.0, 0.0
    worst = []
    for name, W, rows in motifs:
        if W <= 0:
            continue
        used += 1
        pc = math.log(max(W, 2))
        cells = c = 0
        lo = 0.0
        for r in rows:
            q = [(p * W + pc * 0.25) / (W + pc) for p in r]
            for x in q:
                cells += 1
                lo = min(lo, math.log(x / 0.25))
                if x < a.floor:
                    c += 1
        tot_cells += cells; clamped_cells += c
        if c: affected += 1; worst.append((c, W, name, lo))
        low_no = min(low_no, lo)
    low_with = math.log(a.floor / 0.25)
    print(f"motifs read: {len(motifs)} | with nsites > 0: {used}")
    print(f"motifs with at least one cell below the floor ({a.floor}): {affected}")
    print(f"cells below the floor: {clamped_cells} of {tot_cells} ({100*clamped_cells/max(tot_cells,1):.2f}% of all cells)")
    print(f"lowest weight without the floor: {low_no:.2f} | with the floor: about {low_with:.2f} (lowest weight in the 401 HOCOMOCO core models: -5.52)")
    for c, W, name, lo in sorted(worst, reverse=True)[:8]:
        print(f"   {name:28} nsites={W:6d} cells below floor={c:3d} lowest weight without floor={lo:.2f}")

if __name__ == "__main__":
    main()
