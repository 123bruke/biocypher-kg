"""Tests for the Dmel symbol -> FBgn mapping built by scripts/build_mapping.py (issue #374)."""

import gzip
import importlib.util
import json
import pickle
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PICKLE = ROOT / "aux_files" / "dmel" / "flybase_synonym_mapping.pkl"
VERSION = ROOT / "aux_files" / "dmel" / "flybase_synonym_mapping_version.json"

_spec = importlib.util.spec_from_file_location("build_mapping", ROOT / "scripts" / "build_mapping.py")
build_mapping = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(build_mapping)

HEADER = ("##primary_FBid\torganism_abbreviation\tcurrent_symbol\tcurrent_fullname\t"
          "fullname_synonym(s)\tsymbol_synonym(s)\n")


def _write_table(path, rows):
    with gzip.open(path, "wt") as f:
        f.write("## FlyBase Symbol-Synonym Correspondence Table\n")
        f.write(HEADER)
        for row in rows:
            f.write("\t".join(row) + "\n")


def test_only_dmel_genes_are_used(tmp_path):
    table = tmp_path / "fb_synonym_fb_2026_03.tsv.gz"
    _write_table(table, [
        ("FBgn0003944", "Dmel", "Ubx", "Ultrabithorax", "", "Cbx|bx"),
        ("FBgn0288430", "Hsap", "Ubx", "", "", "Cbx"),
        ("FBgn0100001", "Dsim", "Dsim\\Ubx", "", "", "Ubx"),
        ("FBal0000001", "Dmel", "Ubx[1]", "", "", "Ubx"),
    ])
    mapping, _ = build_mapping.build_flybase_synonym_mapping(table)
    assert mapping == {"Ubx": "FBgn0003944", "Cbx": "FBgn0003944", "bx": "FBgn0003944"}


def test_current_symbol_wins_and_shared_synonyms_are_left_out(tmp_path):
    table = tmp_path / "fb_synonym_fb_2026_03.tsv.gz"
    _write_table(table, [
        ("FBgn0039932", "Dmel", "fuss", "fussel", "", "CG11093|CORL|dCORL"),
        ("FBgn0000001", "Dmel", "CORL", "", "", ""),
        ("FBgn0000002", "Dmel", "geneA", "", "", "shared"),
        ("FBgn0000003", "Dmel", "geneB", "", "", "shared|fuss"),
    ])
    mapping, ambiguous = build_mapping.build_flybase_synonym_mapping(table)
    assert mapping["CG11093"] == "FBgn0039932"
    assert mapping["CORL"] == "FBgn0000001"        # current symbol of another gene
    assert mapping["fuss"] == "FBgn0039932"        # not overwritten by a synonym
    assert "shared" not in mapping
    assert ambiguous == {"shared": ["FBgn0000002", "FBgn0000003"]}


@pytest.mark.skipif(not PICKLE.exists(), reason="aux_files/dmel/flybase_synonym_mapping.pkl not present")
@pytest.mark.parametrize("name, fbgn", [
    ("Ubx", "FBgn0003944"),
    ("abd-A", "FBgn0000014"),
    ("Ace", "FBgn0000024"),
    ("CG11093", "FBgn0039932"),
])
def test_committed_pickle_resolves_issue_examples(name, fbgn):
    with open(PICKLE, "rb") as f:
        mapping = pickle.load(f)
    assert mapping[name] == fbgn


@pytest.mark.skipif(not VERSION.exists(), reason="flybase_synonym_mapping_version.json not present")
def test_committed_pickle_release_is_recorded():
    info = json.loads(VERSION.read_text())
    assert info["organism"] == "Dmel"
    assert info["flybase_release"] == "FB2026_03"
