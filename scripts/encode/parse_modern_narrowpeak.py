#!/usr/bin/env python3
"""Join ENCODE metadata with one narrowPeak file per modERN experiment.

Select files by output-type priority and exclude intermediate IDR inputs.
Strip the species suffix from targets while preserving internal hyphens
in names such as Atf-2. See section 1 of the TFBS runbook for the TSV schema."""

import argparse
import csv
import gzip
import os
import sys
import tempfile

DEFAULT_PRIORITY = [
    "optimal idr thresholded peaks",
    "peaks",
    "idr thresholded peaks",
    "conservative idr thresholded peaks",
]
EXCLUDED_OUTPUT_TYPES = {"peaks and background as input for idr"}


def sniff_col(header, candidates):
    lower_header = [h.strip().lower() for h in header]
    for cand in candidates:
        cand_l = cand.lower()
        for i, h in enumerate(lower_header):
            if h == cand_l:
                return i
    return None


def load_metadata(metadata_path, assembly_filter, file_format_filter, priority):
    with open(metadata_path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)

        col_acc = sniff_col(header, ["File accession"])
        col_fmt = sniff_col(header, ["File format"])
        col_out = sniff_col(header, ["Output type"])
        col_target = sniff_col(header, ["Experiment target"])
        col_exp = sniff_col(header, ["Experiment accession"])
        col_biosample = sniff_col(header, ["Biosample term name", "Biosample summary"])
        col_assembly = sniff_col(header, ["File assembly", "Assembly"])
        col_url = sniff_col(header, ["File download URL"])

        required = [("File accession", col_acc), ("File format", col_fmt),
                    ("Output type", col_out), ("Experiment target", col_target),
                    ("Experiment accession", col_exp), ("File download URL", col_url)]
        missing = [n for n, c in required if c is None]
        if missing:
            print(f"[error] required columns not found: {missing}",
                  file=sys.stderr)
            print(f"[info] actual header: {header}", file=sys.stderr)
            sys.exit(1)

        # Group by experiment, keeping only the best Output type
        # available (lowest index in the priority list).
        by_experiment = {}  # exp_acc -> (priority_rank, row_data)
        total = 0
        for row in reader:
            total += 1
            if len(row) <= col_fmt:
                continue
            fmt = row[col_fmt].strip().lower()
            if file_format_filter not in fmt:
                continue
            if col_assembly is not None and assembly_filter:
                asm = row[col_assembly].strip().lower()
                if asm and asm != assembly_filter.lower():
                    continue

            out_type = row[col_out].strip().lower()
            if out_type in EXCLUDED_OUTPUT_TYPES:
                continue
            if out_type not in priority:
                continue
            rank = priority.index(out_type)

            exp_acc = row[col_exp].strip()
            entry = {
                "file_accession": row[col_acc].strip(),
                "target": row[col_target].strip(),
                "biosample": row[col_biosample].strip() if col_biosample is not None else "",
                "output_type": row[col_out].strip(),
                "url": row[col_url].strip(),
            }

            if exp_acc not in by_experiment or rank < by_experiment[exp_acc][0]:
                by_experiment[exp_acc] = (rank, entry)

    records = {e["file_accession"]: e for (_, e) in by_experiment.values()}
    print(f"[info] metadata.tsv: {total} row(s) in total; "
          f"{len(by_experiment)} experiment(s) with a bed-narrowPeak file "
          f"(assembly={assembly_filter}) selected after Output type priority",
          file=sys.stderr)
    return records


# ENCODE and FlyBase use different scaffold names. Handle mitochondrial aliases separately.
STANDARD_SEQUENCES = ("2L", "2R", "3L", "3R", "4", "X", "Y")


def normalize_chrom(name, keep_prefix=False, mito_name="MT"):
    """ENCODE/UCSC names ('chr2L', 'chrX', 'chrM') -> the names used by FlyBase, EVA and Ensembl ('2L', 'X', 'MT').
    Names without the 'chr' prefix are returned unchanged. FlyBase's own FASTA calls the mitochondrion
    'mitochondrion_genome'; EVA and Ensembl call it 'MT' (default here); change it with --mito-name."""
    if keep_prefix:
        return name
    c = name[3:] if name.lower().startswith("chr") else name
    return mito_name if c in ("M", "MT") else c


def parse_tf_from_target(target):
    if "-" in target:
        return target.rsplit("-", 1)[0]
    return target


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def find_local_file(files_dir, file_accession):
    for fname in os.listdir(files_dir):
        if fname.startswith(file_accession):
            return os.path.join(files_dir, fname)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--files-dir", required=True)
    ap.add_argument("--out", default="modern_dmel_tfbs.tsv")
    ap.add_argument("--assembly", default="dm6")
    ap.add_argument("--keep-chr-prefix", action="store_true",
                    help="keep ENCODE names such as chr2L (default: strip the prefix, 2L, as FlyBase/EVA/Ensembl do)")
    ap.add_argument("--keep-scaffolds", action="store_true",
                    help="keep peaks on scaffold names (default: drop them; only 2L 2R 3L 3R 4 X Y and the mitochondrion are kept)")
    ap.add_argument("--mito-name", default="MT", help="name written for the mitochondrion (default MT, as EVA and Ensembl)")
    ap.add_argument("--file-format", default="bed narrowpeak")
    ap.add_argument("--output-type-priority", default=",".join(DEFAULT_PRIORITY),
                     help="comma-separated list, most preferred first "
                          "(case-insensitive); default: " + ",".join(DEFAULT_PRIORITY))
    args = ap.parse_args()

    priority = [p.strip().lower() for p in args.output_type_priority.split(",")]

    metadata = load_metadata(args.metadata, args.assembly, args.file_format, priority)

    n_files_found = 0
    n_files_missing = 0
    n_rows_written = 0
    chrom_counts = {}
    dropped_peaks, dropped_names = 0, set()
    standard = set(STANDARD_SEQUENCES) | {args.mito_name}

    # Keep the temporary table on the destination filesystem for an atomic replacement.
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(args.out))) as tmp_dir:
        tmp_out = os.path.join(tmp_dir, "peaks.tsv")
        with open(tmp_out, "w", newline="") as out_f:
            writer = csv.writer(out_f, delimiter="\t")
            writer.writerow(["chr", "start", "end", "tf", "score",
                              "signalValue", "pValue", "qValue", "peak",
                              "file_accession", "biosample", "output_type"])

            for file_acc, info in metadata.items():
                local_path = find_local_file(args.files_dir, file_acc)
                if local_path is None:
                    n_files_missing += 1
                    continue
                n_files_found += 1

                tf = parse_tf_from_target(info["target"])

                with open_maybe_gz(local_path) as fh:
                    for line in fh:
                        line = line.rstrip("\n")
                        if not line:
                            continue
                        fields = line.split("\t")
                        if len(fields) < 9:
                            continue
                        base = normalize_chrom(fields[0], False, args.mito_name)
                        if base not in standard and not args.keep_scaffolds:
                            dropped_peaks += 1
                            dropped_names.add(base)
                            continue
                        chrom = normalize_chrom(fields[0], args.keep_chr_prefix, args.mito_name)
                        start, end = fields[1], fields[2]
                        chrom_counts[chrom] = chrom_counts.get(chrom, 0) + 1
                        score = fields[4] if len(fields) > 4 else ""
                        signal_value = fields[6] if len(fields) > 6 else ""
                        p_value = fields[7] if len(fields) > 7 else ""
                        q_value = fields[8] if len(fields) > 8 else ""
                        peak = fields[9] if len(fields) > 9 else ""

                        writer.writerow([chrom, start, end, tf, score,
                                          signal_value, p_value, q_value, peak,
                                          file_acc, info["biosample"], info["output_type"]])
                        n_rows_written += 1

        if n_files_missing:
            sys.exit(f"[error] {n_files_missing} expected file(s) missing in {args.files_dir}")
        if not n_rows_written:
            sys.exit("[error] no peaks matched the input selection")

        os.replace(tmp_out, args.out)

    if dropped_peaks:
        print(f"[info] dropped {dropped_peaks} peak(s) on {len(dropped_names)} non-standard sequence name(s) (scaffolds); "
              f"use --keep-scaffolds to keep them", file=sys.stderr)
    print("[info] chromosome names written: " + ", ".join(f"{k}={v}" for k, v in sorted(chrom_counts.items(), key=lambda kv: -kv[1])),
          file=sys.stderr)
    print(f"[ok] {n_files_found} file(s) processed, {n_rows_written} "
          f"peak(s) written to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
