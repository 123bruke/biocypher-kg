"""TADMapAdapter: human TADMap consensus and the per-cell-line D. melanogaster sets."""
import pytest

from biocypher_metta.adapters.tadmap_adapter import TADMapAdapter

HUMAN = (
    "tad,genelist\n"
    "1|chr1|800000|1350000,SAMD11|Ensembl:ENSG00000187634|HGNC:SAMD11;NOC2L|Ensembl:ENSG00000188976|HGNC:NOC2L\n"
)
DMEL = (
    "# dmel TAD gene set, built in house (not a TADMap release)\n"
    "# build documentation: docs/knowledge-graph/tadmap-dmel.md\n"
    "tad,genelist\n"
    "1|2L|7716|17449,l(2)gl|Ensembl:FBgn0002121|FlyBase:l(2)gl\n"
    "2|2L|21643|66422,\n"
    "3|X|100|200,a|Ensembl:FBgn0000001|FlyBase:a;b|Ensembl:FBgn0000002|FlyBase:b\n"
)


def _adapter(tmp_path, text, label, taxon_id, **kwargs):
    path = tmp_path / "tads.csv"
    path.write_text(text)
    return TADMapAdapter(str(path), True, True, taxon_id, label, **kwargs)


def test_human_ids_and_properties(tmp_path):
    [(node_id, label, props)] = list(_adapter(tmp_path, HUMAN, "tad", 9606).get_nodes())
    assert node_id == "SO:chr1_800001_1350000_GRCh38_9606"
    assert label == "tad"
    assert props == {"chr": "chr1", "start": 800001, "end": 1350000, "taxon_id": 9606,
                     "source": "TADMap", "source_url": "https://cb.csail.mit.edu/cb/tadmap/"}
    edges = list(_adapter(tmp_path, HUMAN, "in_tad_region", 9606).get_edges())
    assert [(s, t) for s, t, _, _ in edges] == [("ENSEMBL:ENSG00000187634", node_id), ("ENSEMBL:ENSG00000188976", node_id)]
    assert all("biosample_name" not in p for _, _, _, p in edges)


def test_dmel_skips_comment_lines_and_keeps_empty_tads(tmp_path):
    nodes = list(_adapter(tmp_path, DMEL, "tad", 7227, biosample_stable_id="FBtc0000150").get_nodes())
    assert [n[0] for n in nodes] == [
        "SO:2L_7717_17449_dm6_7227_FBtc0000150",
        "SO:2L_21644_66422_dm6_7227_FBtc0000150",
        "SO:X_101_200_dm6_7227_FBtc0000150",
    ]
    props = nodes[0][2]
    assert props["biosample_stable_id"] == "FBtc0000150"
    assert props["biosample_name"] == "s2rplus"
    assert props["source"] == "GEO GSE101317"
    assert props["source_url"].endswith("acc=GSE101317")


def test_dmel_edges_point_to_the_node_ids(tmp_path):
    node_ids = {n[0] for n in _adapter(tmp_path, DMEL, "tad", 7227, biosample_stable_id="FBtc0000001").get_nodes()}
    edges = list(_adapter(tmp_path, DMEL, "in_tad_region", 7227, biosample_stable_id="FBtc0000001").get_edges())
    assert [(s, t) for s, t, _, _ in edges] == [
        ("FlyBase:FBgn0002121", "SO:2L_7717_17449_dm6_7227_FBtc0000001"),
        ("FlyBase:FBgn0000001", "SO:X_101_200_dm6_7227_FBtc0000001"),
        ("FlyBase:FBgn0000002", "SO:X_101_200_dm6_7227_FBtc0000001"),
    ]
    assert {t for _, t, _, _ in edges} <= node_ids
    props = [p for _, _, _, p in edges]
    assert all(p["biosample_name"] == "kc167" and p["taxon_id"] == 7227 for p in props)
    assert len({id(p) for p in props}) == len(props)  # a new dict per edge


def test_chromosome_filter(tmp_path):
    nodes = list(_adapter(tmp_path, DMEL, "tad", 7227, biosample_stable_id="FBtc0000001", chr="X").get_nodes())
    assert [n[0] for n in nodes] == ["SO:X_101_200_dm6_7227_FBtc0000001"]


@pytest.mark.parametrize("kwargs", [{"taxon_id": 10090}, {"taxon_id": 7227, "biosample_stable_id": "FBtc9999999"}])
def test_unknown_taxon_or_biosample_fails(tmp_path, kwargs):
    taxon_id = kwargs.pop("taxon_id")
    with pytest.raises(ValueError):
        _adapter(tmp_path, DMEL, "tad", taxon_id, **kwargs)
