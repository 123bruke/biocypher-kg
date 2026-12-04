#!/usr/bin/env python3
"""
Validate a JASPAR Drosophila motif dataset before/after a BioCypher build.

Checks both the MEME file (letter-probability matrices) and the motif->gene
mapping TSV, then reports what the JasparMotifAdapter would emit.

The expected JASPAR 2026 CORE insects redundant Drosophila set has 357 motifs.
The count is *not* hardcoded: pass --expected-motifs 357 to assert it, otherwise
the observed value is simply reported (so a future JASPAR release does not fail
for the wrong reason).

Usage:
    python scripts/jaspar/validate_jaspar_dataset.py \
        --meme  /mnt/hdd_1/biocypher-kg/input/dmel/jaspar/dmel_jaspar_v4.meme \
        --map   /mnt/hdd_1/biocypher-kg/input/dmel/jaspar/dmel_motif_map_v4.tsv \
        --expected-motifs 357

Exit code 0 only when no hard errors are found (and the expected count, if
given, matches). Warnings are reported but do not fail the run.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from biocypher_metta.adapters.jaspar_motif_adapter import JasparMotifAdapter

COLUMN_SUM_TOLERANCE = 1e-2
BASES = ("A", "C", "G", "T")


def _validate_meme(adapter: JasparMotifAdapter, motifs: dict, errors: list, warnings: list):
    total_positions = 0
    max_sum_dev = 0.0
    for matrix_id, data in motifs.items():
        length = data["length"]
        for base in BASES:
            values = data["ppm"][base]
            if len(values) != length:
                errors.append(
                    f"MEME {matrix_id}: nucleotide {base} has {len(values)} values, expected {length}"
                )
            for value in values:
                if not math.isfinite(value) or value < 0.0:
                    errors.append(f"MEME {matrix_id}: invalid probability {value} for {base}")
        for pos in range(length):
            total_positions += 1
            prob_sum = sum(data["ppm"][base][pos] for base in BASES)
            max_sum_dev = max(max_sum_dev, abs(prob_sum - 1.0))
            if abs(prob_sum - 1.0) > COLUMN_SUM_TOLERANCE:
                warnings.append(
                    f"MEME {matrix_id} position {pos}: PPM column sums to {prob_sum:.6f} (expected 1.0)"
                )
    return total_positions, max_sum_dev


def _validate_map(adapter: JasparMotifAdapter, errors: list, warnings: list):
    heterodimers = 0
    mapped = []
    for entry in adapter.motif_map.values():
        matrix_id = entry["matrix_id"]
        status = (entry["status"] or "").strip().lower()
        fbgns = entry["fbgns"]
        n_partners = entry["n_partners"]

        if status in adapter.SKIP_STATUSES:
            continue
        if not fbgns:
            warnings.append(f"MAP {matrix_id}: status '{status}' but no FBgns")
            continue
        mapped.append(entry)

        for fbgn in fbgns:
            if not fbgn.startswith("FBgn"):
                errors.append(f"MAP {matrix_id}: invalid FlyBase id '{fbgn}' (expected FBgn...)")
        if len(fbgns) != n_partners:
            warnings.append(
                f"MAP {matrix_id}: n_partners={n_partners} but {len(fbgns)} FBgns present"
            )
        if n_partners > 1:
            heterodimers += 1
    return mapped, heterodimers


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meme", required=True, help="Path to dmel_jaspar_v4.meme")
    parser.add_argument("--map", dest="map_path", required=True, help="Path to dmel_motif_map_v4.tsv")
    parser.add_argument(
        "--expected-motifs",
        type=int,
        default=None,
        help="Assert the number of MEME matrices (e.g. 357 for the JASPAR 2026 dmel set).",
    )
    args = parser.parse_args()

    meme_path = Path(args.meme)
    map_path = Path(args.map_path)
    for path in (meme_path, map_path):
        if not path.is_file():
            print(f"ERROR: file not found: {path}", file=sys.stderr)
            return 2

    errors: list[str] = []
    warnings: list[str] = []

    adapter = JasparMotifAdapter(filepath=str(meme_path), motif_map_path=str(map_path))
    motifs = adapter.parse_meme_file()

    total_positions, max_sum_dev = _validate_meme(adapter, motifs, errors, warnings)
    mapped_entries, heterodimers = _validate_map(adapter, errors, warnings)

    meme_ids = set(motifs)
    map_ids = set(adapter.motif_map)
    motifs_without_map = sorted(meme_ids - map_ids)
    map_without_motif = sorted(map_ids - meme_ids)
    if motifs_without_map:
        warnings.append(
            f"{len(motifs_without_map)} MEME motif(s) absent from mapping file: {motifs_without_map[:5]}"
        )
    if map_without_motif:
        warnings.append(
            f"{len(map_without_motif)} mapping row(s) absent from MEME file: {map_without_motif[:5]}"
        )

    nodes = list(adapter.get_nodes())
    node_ids = [node[0] for node in nodes]
    duplicate_ids = sorted(k for k, v in Counter(node_ids).items() if v > 1)

    all_target_genes = set()
    partner_gene_records = 0
    for entry in mapped_entries:
        all_target_genes.update(entry["fbgns"])
        partner_gene_records += len(entry["fbgns"])

    # Report multiple matrices mapping to one gene (deduplicated to one node).
    matrices_per_gene: dict[str, list[str]] = defaultdict(list)
    for entry in mapped_entries:
        for fbgn in entry["fbgns"]:
            matrices_per_gene[fbgn].append(entry["matrix_id"])
    multi_matrix_genes = {
        gene: ids for gene, ids in matrices_per_gene.items() if len(ids) > 1
    }

    print("=" * 72)
    print("JASPAR DROSOPHILA MOTIF DATASET VALIDATION")
    print("=" * 72)
    print(f"MEME file          : {meme_path}")
    print(f"Mapping file       : {map_path}")
    print(f"Motif matrices     : {len(motifs)}")
    print(f"Matrix positions   : {total_positions}")
    print(f"Max PPM col dev    : {max_sum_dev:.3e}")
    print(f"Mapping rows       : {len(adapter.motif_map)}")
    print(f"Mapped (emittable) : {len(mapped_entries)}")
    print(f"Heterodimers       : {heterodimers}")
    print(f"Partner-gene recs  : {partner_gene_records}")
    print(f"Status categories  : {dict(sorted(adapter.status_counts.items()))}")
    print(f"Distinct genes     : {len(all_target_genes)}")
    print(f"Emitted motif nodes: {len(nodes)}")
    print(f"Gene recs deduped  : {partner_gene_records - len(nodes)}")
    print(f"Duplicate node ids : {len(duplicate_ids)}")
    print(f"Genes, >1 matrix   : {len(multi_matrix_genes)} (deduplicated deterministically)")

    if args.expected_motifs is not None:
        if len(motifs) != args.expected_motifs:
            errors.append(
                f"MEME motif count {len(motifs)} != expected {args.expected_motifs}"
            )
        else:
            print(f"Expected count     : {args.expected_motifs} (OK)")

    if duplicate_ids:
        errors.append(f"duplicate motif node ids: {duplicate_ids[:10]}")
    for matrix_id, data in motifs.items():
        if data["length"] < 1:
            errors.append(f"MEME {matrix_id}: empty/degenerate matrix (length {data['length']})")

    if errors:
        print("\nERRORS:")
        for error in errors:
            print(f"  - {error}")
    if warnings:
        print("\nWARNINGS:")
        for warning in warnings:
            print(f"  - {warning}")
    if not errors and not warnings:
        print("\nAll checks passed.")
    elif not errors:
        print("\nValidation passed with warnings.")

    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
