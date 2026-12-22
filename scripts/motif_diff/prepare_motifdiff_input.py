#!/usr/bin/env python3
"""
Step 5, stage B: prepares the variant list (EVA VCF) for MotifDiff (getDiff)
and checks every REF against the FASTA BEFORE the run.

Why: the MotifDiff code (util.py, vcfData.__getitem__) has
    assert seg[windowsize-1:-(windowsize-1)] == r
so a single REF that does not match the FASTA stops the whole run; and
    self.limits[c]
raises KeyError when the sequence is not in the FASTA. This script removes those cases
(and counts them by reason) so that getDiff runs to the end.

Output: TSV without a header, columns  chr  pos  ID  ref  alt
(columns 0-4 are the only ones getDiff reads).

Default: SNVs only (one ALT allele, 1 base ACGT). Indels only with --include-indels,
limited by --max-len (the tensor of each batch is sized by the longest allele in the batch).

Usage:
  python3 prepare_motifdiff_input.py --vcf eva_dmel.vcf.gz \
      --fasta dmel-all-chromosome-r6.69.fasta --out dmel_variants.tsv \
      --rejects dmel_rejects.tsv
"""
import argparse
import collections
import gzip
import sys


def open_text(path):
    return gzip.open(path, "rt") if path.endswith((".gz", ".bgz")) else open(path)


def load_fasta(path):
    """Loads the FASTA into memory (dmel genome ~140 Mb). Sequence name =
    first token of the header line (what pysam/samtools use)."""
    seqs, name, chunks = {}, None, []
    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--fasta", required=True, help="PLAIN FASTA (or ordinary .gz), not indexed bgzip")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rejects", default=None, help="TSV with every dropped variant and the reason")
    ap.add_argument("--include-indels", action="store_true")
    ap.add_argument("--max-len", type=int, default=50,
                    help="with --include-indels, drop a variant whose REF or ALT is longer than this")
    ap.add_argument("--rename-seq", action="append", default=[], metavar="OLD=NEW",
                    help="rename a sequence of the VCF to the name used in the FASTA before "
                         "any other step, e.g. MT=mitochondrion_genome (repeatable). The output "
                         "file uses the NEW name, which is what getDiff looks up in the FASTA.")
    ap.add_argument("--keep-dot-ids", action="store_true",
                    help="keep variants whose ID is '.' (dropped by default: they match no KG node)")
    args = ap.parse_args()

    rename = {}
    for item in args.rename_seq:
        if "=" not in item:
            sys.exit(f"[ERROR] --rename-seq expects OLD=NEW, got '{item}'")
        old, new = item.split("=", 1)
        rename[old] = new
    print(f"[info] loading FASTA {args.fasta} ...", file=sys.stderr)
    genome = load_fasta(args.fasta)
    print(f"[info] {len(genome)} sequences in the FASTA", file=sys.stderr)

    reasons = collections.Counter()
    ref_checked = collections.Counter()   # per chromosome
    ref_bad = collections.Counter()
    kept = 0
    total = 0
    rej = open(args.rejects, "w") if args.rejects else None
    if rej:
        rej.write("reason\tchr\tpos\tid\tref\talt\n")

    def reject(why, c, p, i, r, a):
        reasons[why] += 1
        if rej:
            rej.write(f"{why}\t{c}\t{p}\t{i}\t{r}\t{a}\n")

    with open_text(args.vcf) as f, open(args.out, "w") as out:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            c, p, i, r, a = cols[0], cols[1], cols[2], cols[3], cols[4]
            c = rename.get(c, c)
            total += 1

            if "," in a:
                reject("multiallelic", c, p, i, r, a); continue
            if c not in genome:
                reject("sequence_not_in_fasta", c, p, i, r, a); continue
            if i == "." and not args.keep_dot_ids:
                reject("missing_id", c, p, i, r, a); continue
            if not (set(r.upper()) <= set("ACGT") and set(a.upper()) <= set("ACGT")):
                reject("allele_not_ACGT", c, p, i, r, a); continue
            is_snv = (len(r) == 1 and len(a) == 1)
            if not is_snv:
                if not args.include_indels:
                    reject("not_SNV", c, p, i, r, a); continue
                if len(r) > args.max_len or len(a) > args.max_len:
                    reject("allele_longer_than_max_len", c, p, i, r, a); continue
            try:
                pos = int(p)
            except ValueError:
                reject("invalid_pos", c, p, i, r, a); continue

            # same comparison as the MotifDiff assert (VCF pos is 1-based)
            fa = genome[c][pos - 1: pos - 1 + len(r)]
            ref_checked[c] += 1
            if fa != r:
                ref_bad[c] += 1
                reject("ref_differs_from_fasta", c, p, i, r, a); continue

            out.write(f"{c}\t{p}\t{i}\t{r}\t{a}\n")
            kept += 1
    if rej:
        rej.close()

    print(f"\n[summary] variant lines read: {total}", file=sys.stderr)
    print(f"[summary] kept: {kept}", file=sys.stderr)
    for why, n in reasons.most_common():
        print(f"[summary] dropped as {why}: {n}", file=sys.stderr)

    print("\n[assembly check] REF vs FASTA, per sequence (only variants that reached this step):",
          file=sys.stderr)
    worst = 0.0
    for c in sorted(ref_checked):
        frac = ref_bad[c] / ref_checked[c]
        worst = max(worst, frac)
        print(f"   {c}\tchecked={ref_checked[c]}\tdiffering={ref_bad[c]}\t({100*frac:.2f}%)",
              file=sys.stderr)
    if worst > 0.01:
        print("[WARNING] more than 1% of REF alleles differ from the FASTA in some sequence: "
              "probably a different assembly/version. Do NOT run getDiff until this is resolved.",
              file=sys.stderr)
    print(f"\n[ok] {kept} variants in {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
