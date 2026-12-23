#!/usr/bin/env python3
"""
Build a TADMap-format gene-set CSV for D. melanogaster (dm6 / FlyBase r6.x).

Output format (identical in shape to TADMap_geneset_hs.csv):

    tad,genelist
    1|2L|5000|21000,SYM1|Ensembl:FBgn0000001|FlyBase:SYM1;SYM2|Ensembl:FBgn0000002|FlyBase:SYM2
    2|2L|21000|34500,

- tad      = <1-based running id>|<chrom>|<start>|<end>   (coordinates as in the input BED, 0-based half-open)
- genelist = ';'-separated genes; each gene = <symbol>|Ensembl:<FBgn>|FlyBase:<symbol>
             (Ensembl uses FlyBase FBgn IDs as D. melanogaster gene stable IDs, so the
             second field is what TADMapAdapter.get_edges() reads via gene[1].split(':')[1])
- A gene is listed in every TAD it overlaps by >= 1 bp ("partially or fully contained",
  as in the human TADMap file). TADs with no genes are kept with an empty genelist.
- Gene universe: protein-coding genes = FlyBase `gene` features with >= 1 `mRNA` child
  (the human TADMap file lists protein-coding genes only).

Inputs
  --tads   BED-like file (optionally .gz), first three columns chrom/start/end, ALREADY on dm6.
           Lines starting with '#', 'track', 'browser' or a non-integer start are skipped.
           A 'chr' prefix is stripped (chr2L -> 2L) to match FlyBase/EVA/Ensembl naming.
  --gff    FlyBase GFF3 (e.g. dmel-all-r6.69.gff.gz).
  --gene-id-map  optional TSV (header; columns flybase_id, gtf_id, ...) from scripts/dmel/build_dmel_gene_id_to_gtf_map.py.
           The KG's dmel gene nodes come from the Ensembl GTF, whose FlyBase annotation is older than the GFF; a gene that
           FlyBase re-annotated since then has a new FBgn that is not a gene node. With the map, field 2 of each gene gets
           the GTF id (e.g. dysf: FBgn0290398 -> FBgn0039411); the symbols stay as in the GFF.
  --header optional line written as '# <text>' before 'tad,genelist' (repeatable): provenance lines.

Usage
  python build_tad_geneset_dmel.py --tads tads_dm6.bed --gff dmel-all-r6.69.gff.gz \
      --gene-id-map dmel_fb2026_03_to_bdgp6_54.tsv --header "cell line: S2R+ ..." \
      --out tad_geneset_dmel_S2Rplus_GSE101317.csv
"""
import argparse
import bisect
import gzip
import statistics
import sys
from collections import defaultdict
from urllib.parse import unquote

MAIN_CHROMS = ["2L", "2R", "3L", "3R", "4", "X", "Y"]
FORBIDDEN = {",", ";", "|"}  # field separators of the output format


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def norm_chrom(c):
    return c[3:] if c.startswith("chr") else c


def read_tads(path, chroms):
    tads = defaultdict(list)
    skipped_chrom = defaultdict(int)
    with open_any(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t") if "\t" in line else line.split()
            try:
                start, end = int(f[1]), int(f[2])
            except (IndexError, ValueError):
                continue  # header or malformed line
            chrom = norm_chrom(f[0])
            if chrom not in chroms:
                skipped_chrom[chrom] += 1
                continue
            if start >= end:
                sys.exit(f"[error] TAD with start >= end: {line.strip()}")
            tads[chrom].append((start, end))
    for c in tads:
        tads[c].sort()
        overlaps = sum(1 for a, b in zip(tads[c], tads[c][1:]) if b[0] < a[1])
        if overlaps:
            print(f"[warn] {c}: {overlaps} pair(s) of adjacent TADs overlap "
                  f"(nested/hierarchical calls or liftOver artefacts?)", file=sys.stderr)
    if skipped_chrom:
        print(f"[info] TAD rows skipped (chromosome not in --chroms): {dict(skipped_chrom)}",
              file=sys.stderr)
    return tads


def parse_attrs(s):
    out = {}
    for kv in s.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def read_protein_coding_genes(path, chroms):
    genes = {}            # FBgn -> (chrom, start0, end, symbol)
    has_mrna = set()
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            ftype = f[2]
            if ftype == "gene":
                chrom = norm_chrom(f[0])
                if chrom not in chroms:
                    continue
                a = parse_attrs(f[8])
                fbgn = a.get("ID", "")
                if not fbgn.startswith("FBgn"):
                    continue
                symbol = unquote(a.get("Name", fbgn))
                genes[fbgn] = (chrom, int(f[3]) - 1, int(f[4]), symbol)  # GFF 1-based closed -> 0-based half-open
            elif ftype == "mRNA":
                for p in parse_attrs(f[8]).get("Parent", "").split(","):
                    if p.startswith("FBgn"):
                        has_mrna.add(p)
    pc = {g: v for g, v in genes.items() if g in has_mrna}
    print(f"[info] genes on {sorted(chroms)}: {len(genes)}; protein-coding (>=1 mRNA): {len(pc)}",
          file=sys.stderr)
    bad = [(g, v[3]) for g, v in pc.items() if FORBIDDEN & set(v[3])]
    if bad:
        sys.exit(f"[error] gene symbols containing ',', ';' or '|' would break the CSV: {bad[:10]}")
    return pc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tads", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--gene-id-map", default=None, help="TSV flybase_id -> gtf_id (see above)")
    ap.add_argument("--header", action="append", default=[], help="provenance line written as '# <text>' (repeatable)")
    ap.add_argument("--chroms", default=",".join(MAIN_CHROMS),
                    help="comma-separated chromosome names to keep (default: main arms)")
    args = ap.parse_args()
    chroms = set(args.chroms.split(","))

    tads = read_tads(args.tads, chroms)
    genes = read_protein_coding_genes(args.gff, chroms)
    id_map = {}
    if args.gene_id_map:
        with open(args.gene_id_map) as fh:
            head = next(fh).rstrip("\n").split("\t")
            if head[:2] != ["flybase_id", "gtf_id"]:
                sys.exit(f"[error] --gene-id-map: expected header flybase_id, gtf_id, ...; got {head}")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0]:
                    id_map[f[0]] = f[1]
    remapped = set()

    genes_by_chrom = defaultdict(list)
    for fbgn, (c, s, e, sym) in genes.items():
        genes_by_chrom[c].append((s, e, fbgn, sym))
    for c in genes_by_chrom:
        genes_by_chrom[c].sort()

    order = [c for c in MAIN_CHROMS if c in tads] + sorted(c for c in tads if c not in MAIN_CHROMS)
    tad_id = 0
    assigned = defaultdict(int)
    per_tad_counts = []
    with open(args.out, "w") as out:
        for h in args.header:
            out.write(f"# {h}\n")
        out.write("tad,genelist\n")
        for c in order:
            glist = genes_by_chrom.get(c, [])
            starts = [g[0] for g in glist]
            max_len = max((g[1] - g[0] for g in glist), default=0)
            for ts, te in tads[c]:
                tad_id += 1
                # candidates: genes whose start lies in [ts - max_len, te)
                lo = bisect.bisect_left(starts, ts - max_len)
                hi = bisect.bisect_left(starts, te)
                hits = [g for g in glist[lo:hi] if g[0] < te and g[1] > ts]
                for g in hits:
                    assigned[g[2]] += 1
                per_tad_counts.append(len(hits))
                remapped.update(g[2] for g in hits if g[2] in id_map)
                field = ";".join(f"{sym}|Ensembl:{id_map.get(fbgn, fbgn)}|FlyBase:{sym}" for _, _, fbgn, sym in hits)
                out.write(f"{tad_id}|{c}|{ts}|{te},{field}\n")

    n_tads = len(per_tad_counts)
    lens = [te - ts for c in tads for ts, te in tads[c]]
    print(f"[summary] tads={n_tads} median_tad_len={statistics.median(lens) if lens else 0:.0f} "
          f"empty_tads={sum(1 for n in per_tad_counts if n == 0)} "
          f"median_genes_per_tad={statistics.median(per_tad_counts) if per_tad_counts else 0} "
          f"singleton_tads={sum(1 for n in per_tad_counts if n == 1)}", file=sys.stderr)
    print(f"[summary] protein_coding_genes={len(genes)} assigned={len(assigned)} "
          f"unassigned(in gaps/outside TADs)={len(genes) - len(assigned)} "
          f"in_multiple_tads={sum(1 for v in assigned.values() if v > 1)}", file=sys.stderr)
    if args.gene_id_map:
        print(f"[summary] gene ids replaced by --gene-id-map: {len(remapped)} gene(s) "
              f"({', '.join(sorted(remapped)) or 'none'})", file=sys.stderr)
    print(f"[ok] written {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
