#!/usr/bin/env python3
"""Verify the narrowPeak files selected for each experiment by size and MD5.

Write URLs for missing or corrupt files using the parser's output-type priority."""

import argparse
import csv
import hashlib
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


def md5_of_file(path, chunk_size=1024 * 1024):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def find_local_file(files_dir, file_accession):
    for fname in os.listdir(files_dir):
        if fname.startswith(file_accession):
            return os.path.join(files_dir, fname)
    return None


def select_best_per_experiment(metadata_path, assembly_filter, file_format_filter, priority):
    with open(metadata_path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)

        col_acc = sniff_col(header, ["File accession"])
        col_fmt = sniff_col(header, ["File format"])
        col_out = sniff_col(header, ["Output type"])
        col_exp = sniff_col(header, ["Experiment accession"])
        col_assembly = sniff_col(header, ["File assembly", "Assembly"])
        col_url = sniff_col(header, ["File download URL"])
        col_md5 = sniff_col(header, ["md5sum"])
        col_size = sniff_col(header, ["Size", "File size"])

        required = [("File accession", col_acc), ("File format", col_fmt),
                    ("Output type", col_out), ("Experiment accession", col_exp),
                    ("File download URL", col_url), ("md5sum", col_md5)]
        missing = [n for n, c in required if c is None]
        if missing:
            print(f"[error] required columns not found: {missing}",
                  file=sys.stderr)
            print(f"[info] actual header: {header}", file=sys.stderr)
            sys.exit(1)

        by_experiment = {}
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
            if out_type in EXCLUDED_OUTPUT_TYPES or out_type not in priority:
                continue
            rank = priority.index(out_type)

            exp_acc = row[col_exp].strip()
            entry = {
                "file_accession": row[col_acc].strip(),
                "url": row[col_url].strip(),
                "md5": row[col_md5].strip().lower(),
                "size": row[col_size].strip() if col_size is not None else None,
            }
            if exp_acc not in by_experiment or rank < by_experiment[exp_acc][0]:
                by_experiment[exp_acc] = (rank, entry)

    return total, {e["file_accession"]: e for (_, e) in by_experiment.values()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--files-dir", required=True)
    ap.add_argument("--out-urls", default="urls_remaining.txt")
    ap.add_argument("--file-format", default="bed narrowpeak")
    ap.add_argument("--assembly", default="dm6")
    ap.add_argument("--output-type-priority", default=",".join(DEFAULT_PRIORITY))
    args = ap.parse_args()

    priority = [p.strip().lower() for p in args.output_type_priority.split(",")]

    total, expected_files = select_best_per_experiment(
        args.metadata, args.assembly, args.file_format, priority)

    ok_count = 0
    missing_count = 0
    corrupt_count = 0
    to_download = []

    for file_acc, info in expected_files.items():
        local_path = find_local_file(args.files_dir, file_acc)

        if local_path is None:
            missing_count += 1
            to_download.append(info["url"])
            continue

        if info["size"]:
            actual_size = os.path.getsize(local_path)
            if str(actual_size) != str(info["size"]):
                print(f"  [size mismatch] {file_acc}: expected "
                      f"{info['size']}B, found {actual_size}B", file=sys.stderr)
                corrupt_count += 1
                to_download.append(info["url"])
                continue

        actual_md5 = md5_of_file(local_path)
        if actual_md5 != info["md5"]:
            print(f"  [md5 mismatch] {file_acc}: expected {info['md5']}, "
                  f"found {actual_md5}", file=sys.stderr)
            corrupt_count += 1
            to_download.append(info["url"])
            continue

        ok_count += 1

    with open(args.out_urls, "w") as f:
        f.write("\n".join(to_download) + ("\n" if to_download else ""))

    print(f"\n[summary] total_metadata_rows={total} "
          f"expected_experiments={len(expected_files)} "
          f"ok={ok_count} missing={missing_count} corrupt={corrupt_count}",
          file=sys.stderr)
    print(f"[ok] {len(to_download)} remaining URL(s) written to {args.out_urls}",
          file=sys.stderr)
    if to_download:
        print(f"\n[next step] run: wget -c -i {args.out_urls}", file=sys.stderr)


if __name__ == "__main__":
    main()
