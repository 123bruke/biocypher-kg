"""
Build the D. melanogaster symbol -> FBgn mapping pickle from FlyBase's synonyms table.

This script reads fb_synonym_fb_*.tsv.gz and creates the pickle used by EPDAdapter for fly
(aux_files/dmel/flybase_synonym_mapping.pkl), plus a JSON file next to it that records the
source file and FlyBase release.

Rules:
- only rows with organism_abbreviation 'Dmel' and a primary_FBid starting with 'FBgn' are used
  (the table also lists human, mouse and other Drosophila genes);
- a current symbol always maps to its own gene;
- a symbol synonym is used only when it is not the current symbol of another gene and it
  belongs to a single gene; a synonym shared by several genes is ambiguous and left out.

Usage:
    python scripts/build_mapping.py aux_files/dmel/fb_synonym_fb_2026_03.tsv.gz aux_files/dmel/flybase_synonym_mapping.pkl
"""

import csv
import gzip
import json
import pickle
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

ORGANISM = 'Dmel'


def _read_rows(synonym_file_path):
    """Yield the table rows as dicts; the header is the last '##' comment line before the data."""
    header = None
    with gzip.open(synonym_file_path, 'rt', encoding='utf-8') as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('#'):
                if line.startswith('##primary_FBid') or line.startswith('#primary_FBid'):
                    header = [c.strip() for c in line.lstrip('#').rstrip('\n').split('\t')]
                continue
            if header is None:
                raise ValueError(f"No header line found in {synonym_file_path}")
            values = [v.strip() for v in line.rstrip('\n').split('\t')]
            yield dict(zip(header, values))


def build_flybase_synonym_mapping(synonym_file_path):
    """Build mapping from Dmel gene symbols and synonyms to FBgn IDs.

    Returns:
    - symbol_to_fbgn: dict of symbol -> FBgn
    - ambiguous: dict of synonym -> sorted list of FBgn ids it was left out for
    """
    synonym_file_path = Path(synonym_file_path)
    if not synonym_file_path.exists():
        raise FileNotFoundError(f"Synonym file not found: {synonym_file_path}")

    current = {}
    synonym_genes = {}
    for row in _read_rows(synonym_file_path):
        fbgn = row.get('primary_FBid', '')
        if not fbgn.startswith('FBgn') or row.get('organism_abbreviation') != ORGANISM:
            continue

        current_symbol = row.get('current_symbol', '')
        if current_symbol:
            if current_symbol in current and current[current_symbol] != fbgn:
                raise ValueError(f"Current symbol {current_symbol} used by {current[current_symbol]} and {fbgn}")
            current[current_symbol] = fbgn

        for synonym in row.get('symbol_synonym(s)', '').split('|'):
            synonym = synonym.strip()
            if synonym:
                synonym_genes.setdefault(synonym, set()).add(fbgn)

    symbol_to_fbgn = dict(current)
    ambiguous = {}
    for synonym, genes in synonym_genes.items():
        if synonym in current:
            continue
        if len(genes) == 1:
            symbol_to_fbgn[synonym] = next(iter(genes))
        else:
            ambiguous[synonym] = sorted(genes)

    return symbol_to_fbgn, ambiguous


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python scripts/build_mapping.py <synonym_file> <output_pickle>")
        sys.exit(1)

    synonym_file = Path(sys.argv[1])
    output_pickle = Path(sys.argv[2])

    print(f"Building mapping from {synonym_file}...")
    mapping, ambiguous = build_flybase_synonym_mapping(synonym_file)

    print(f"Saving mapping to {output_pickle}...")
    with open(output_pickle, 'wb') as f:
        pickle.dump(mapping, f)

    release = re.search(r"fb_(\d{4}_\d{2})", synonym_file.name)
    version_file = output_pickle.with_name(output_pickle.stem + '_version.json')
    with open(version_file, 'w') as f:
        json.dump({
            "generated_by": "scripts/build_mapping.py",
            "generated_at": datetime.now(timezone.utc).isoformat(timespec='seconds'),
            "source_file": synonym_file.name,
            "source_url": f"https://s3ftp.flybase.org/releases/FB{release.group(1)}/precomputed_files/synonyms/{synonym_file.name}" if release else None,
            "flybase_release": f"FB{release.group(1)}" if release else None,
            "organism": ORGANISM,
            "entries": len(mapping),
            "genes": len(set(mapping.values())),
            "ambiguous_synonyms_left_out": len(ambiguous),
        }, f, indent=2)
        f.write('\n')

    print(f"Mapping saved. Total symbols: {len(mapping)} | ambiguous synonyms left out: {len(ambiguous)}")
    print(f"Release info saved to {version_file}")
