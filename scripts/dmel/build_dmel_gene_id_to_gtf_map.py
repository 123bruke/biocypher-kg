#!/usr/bin/env python3
"""Map current FlyBase gene ids (FBgn) to the ids used by the Ensembl dmel GTF that the KG's gene nodes come from.

Why: the dmel gene nodes come from the Ensembl GTF (BDGP6.54, FlyBase annotation of 2023-09). Inputs built from a newer FlyBase
release (GFF r6.69, the FB2026_03 tables) use the FBgn that FlyBase gave to genes it later merged, split or re-annotated, and those
ids are not gene nodes in the KG. Example: dysf is FBgn0290398 in FB2026_03 and FBgn0039411 in the GTF. FlyBase keeps every retired
id as a secondary id of the current gene, so the GTF id of a current gene is found among its secondary ids.

Rule (one row per current Dmel primary FBgn that is NOT a GTF gene id):
  - exactly one of its secondary ids is a GTF gene id  -> mapped to it (relation 'secondary id in the GTF')
  - several are, and exactly one of them has the current symbol as its GTF gene_name
                                                      -> mapped to that one (relation 'secondary id in the GTF, same symbol');
                                                         e.g. Or67c, a merge of Or67c (FBgn0036078) and lncRNA:CR44541 (FBgn0265734)
  - otherwise (none, or several without one same-symbol match) -> not mapped; written to --notes with the reason and the candidates
A current id that is already a GTF gene id is left out (nothing to do).

Inputs
  --table  FlyBase fbgn_annotation_ID_*.tsv(.gz) (columns: gene_symbol, organism_abbreviation, primary_FBgn#, secondary_FBgn#(s), ...)
  --gtf    Ensembl dmel GTF (.gz), e.g. Drosophila_melanogaster.BDGP6.54.63.gtf.gz; gene ids are read from the 'gene' lines
Outputs
  --out    TSV: flybase_id, gtf_id, symbol, relation
  --notes  TSV: flybase_id, symbol, reason, candidates (secondary ids found in the GTF, ';'-separated)
"""
import argparse
import gzip
import re
import sys


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def gtf_gene_ids(path):
    """gene id -> gene_name ('' when the GTF gives none)"""
    ids, pat, name_pat = {}, re.compile(r'gene_id "([^"]+)"'), re.compile(r'gene_name "([^"]+)"')
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if len(p) == 9 and p[2] == "gene":
                m = pat.search(p[8])
                if m:
                    n = name_pat.search(p[8])
                    ids[m.group(1)] = n.group(1) if n else ""
    return ids


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--notes", required=True)
    a = ap.parse_args()

    gtf = gtf_gene_ids(a.gtf)
    if not gtf:
        sys.exit("[ERROR] no gene ids read from the GTF")
    mapped, notes, n_current = [], [], 0
    with open_text(a.table) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 4 or p[1] != "Dmel" or not p[2].startswith("FBgn"):
                continue
            n_current += 1
            symbol, primary = p[0], p[2]
            if primary in gtf:
                continue
            cands = [s for s in p[3].split(",") if s in gtf]
            same = [c for c in cands if gtf[c] == symbol]
            if len(cands) == 1:
                mapped.append((primary, cands[0], symbol, "secondary id in the GTF"))
            elif len(cands) > 1 and len(same) == 1:
                mapped.append((primary, same[0], symbol, "secondary id in the GTF, same symbol"))
            else:
                reason = "no secondary id in the GTF" if not cands else f"{len(cands)} secondary ids in the GTF"
                notes.append((primary, symbol, reason, ";".join(cands)))

    with open(a.out, "w") as o:
        o.write("flybase_id\tgtf_id\tsymbol\trelation\n")
        for r in sorted(mapped):
            o.write("\t".join(r) + "\n")
    with open(a.notes, "w") as o:
        o.write("flybase_id\tsymbol\treason\tcandidates\n")
        for r in sorted(notes):
            o.write("\t".join(r) + "\n")
    print(f"[summary] Dmel primary ids in the table={n_current} GTF gene ids={len(gtf)} "
          f"not in the GTF={len(mapped) + len(notes)} mapped={len(mapped)} not_mapped={len(notes)}", file=sys.stderr)
    print(f"[ok] map written to {a.out}; unmapped ids written to {a.notes}", file=sys.stderr)


if __name__ == "__main__":
    main()
