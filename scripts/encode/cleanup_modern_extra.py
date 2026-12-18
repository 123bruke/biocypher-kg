#!/usr/bin/env python3
"""List downloaded files excluded by the assembly and output-type filters.

Review extra_files_to_remove.txt before passing --delete. Files with unknown
accessions are excluded from the removal list.

    python3 cleanup_modern_extra.py --metadata metadata.tsv --files-dir ."""

import argparse
import csv
import os
import sys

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


def compute_needed_accessions(metadata_path, assembly_filter, file_format_filter, priority):
    """Return selected accessions and all accessions in the metadata."""
    with open(metadata_path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)

        col_acc = sniff_col(header, ["File accession"])
        col_fmt = sniff_col(header, ["File format"])
        col_out = sniff_col(header, ["Output type"])
        col_exp = sniff_col(header, ["Experiment accession"])
        col_assembly = sniff_col(header, ["File assembly", "Assembly"])

        required = [("File accession", col_acc), ("File format", col_fmt),
                    ("Output type", col_out), ("Experiment accession", col_exp)]
        missing = [n for n, c in required if c is None]
        if missing:
            print(f"[error] required columns not found: {missing}",
                  file=sys.stderr)
            sys.exit(1)

        all_accessions_in_metadata = set()
        by_experiment = {}

        for row in reader:
            if len(row) <= col_fmt:
                continue
            file_acc = row[col_acc].strip()
            all_accessions_in_metadata.add(file_acc)

            fmt = row[col_fmt].strip().lower()
            if file_format_filter not in fmt:
                continue
            if col_assembly is not None and assembly_filter:
                asm = row[col_assembly].strip().lower()
                if asm and asm != assembly_filter.lower():
                    continue

            out_type = row[col_out].strip().lower()
            if out_type in EXCLUDED_OUTPUT_TYPES or out_type not in priority:
                continue
            rank = priority.index(out_type)

            exp_acc = row[col_exp].strip()
            if exp_acc not in by_experiment or rank < by_experiment[exp_acc][0]:
                by_experiment[exp_acc] = (rank, file_acc)

        needed = {acc for (_, acc) in by_experiment.values()}
        return needed, all_accessions_in_metadata


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--files-dir", required=True)
    ap.add_argument("--assembly", default="dm6")
    ap.add_argument("--file-format", default="bed narrowpeak")
    ap.add_argument("--output-type-priority", default=",".join(DEFAULT_PRIORITY))
    ap.add_argument("--delete", action="store_true",
                     help="Delete the listed files. The default is a dry run.")
    ap.add_argument("--extra-list-out", default="extra_files_to_remove.txt",
                     help="File to write the list of extra paths to.")
    args = ap.parse_args()

    priority = [p.strip().lower() for p in args.output_type_priority.split(",")]

    needed, all_in_metadata = compute_needed_accessions(
        args.metadata, args.assembly, args.file_format, priority)

    print(f"[info] {len(needed)} required file(s) ({args.assembly}, output-type priority)",
          file=sys.stderr)
    print(f"[info] {len(all_in_metadata)} distinct accession(s) in the whole metadata.tsv "
          f"(all assemblies/output types)", file=sys.stderr)

    local_files = os.listdir(args.files_dir)

    extra = []
    unknown = []
    kept = 0

    for fname in local_files:
        # accession = the part of the file name before the first '.'
        # (ENCFFxxxxxxx.bed.gz -> ENCFFxxxxxxx)
        acc = fname.split(".")[0]

        if acc in needed:
            kept += 1
        elif acc in all_in_metadata:
            extra.append(fname)
        else:
            unknown.append(fname)

    print(f"\n[summary] kept={kept} extra={len(extra)} unknown={len(unknown)}", file=sys.stderr)

    if unknown:
        print(f"\n[info] Skipping {len(unknown)} files without a matching metadata accession.",
              file=sys.stderr)
        for u in unknown[:10]:
            print("   ", u, file=sys.stderr)
        if len(unknown) > 10:
            print(f"    ... (+{len(unknown)-10} more)", file=sys.stderr)

    with open(args.extra_list_out, "w") as f:
        for fname in extra:
            f.write(os.path.join(args.files_dir, fname) + "\n")
    print(f"\n[ok] list of {len(extra)} extra file(s) written to "
          f"{args.extra_list_out}", file=sys.stderr)

    if not args.delete:
        print(f"[dry run] Review {args.extra_list_out} before using --delete.", file=sys.stderr)
        return

    removed = 0
    for fname in extra:
        path = os.path.join(args.files_dir, fname)
        try:
            os.remove(path)
            removed += 1
        except OSError as e:
            print(f"  [error removing] {path}: {e}", file=sys.stderr)

    print(f"\n[ok] {removed} file(s) removed.", file=sys.stderr)


if __name__ == "__main__":
    main()
