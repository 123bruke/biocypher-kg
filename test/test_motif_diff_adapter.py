import pytest

from biocypher_metta.adapters.jaspar_motif_adapter import JasparMotifAdapter
from biocypher_metta.adapters.motif_diff_adapter import MotifDiffAdapter


class MockHGNCProcessor:
    def get_ensembl_id(self, symbol):
        return {"CTCF": "ENSG00000102974"}.get(symbol)


def test_skip_statuses_matches_jaspar():
    assert MotifDiffAdapter.SKIP_STATUSES == JasparMotifAdapter.SKIP_STATUSES


def test_map_mode_requires_status_column(tmp_path):
    map_path = tmp_path / "motif_map_missing_status.tsv"
    diff_path = tmp_path / "diff.tsv"

    map_path.write_text(
        "motif_name_in_diff_header\tmatrix_id\tfbgns\tn_partners\n"
        "MA0010.1 br\tMA0010.1\tFBgn0000210\t1\n",
        encoding="utf-8",
    )
    diff_path.write_text("rsid\tMA0010.1 br\nrs100\t0.5\n", encoding="utf-8")

    with pytest.raises(ValueError, match="missing required column.*status"):
        MotifDiffAdapter(
            filepath=str(diff_path),
            label="tf_snp",
            taxon_id=7227,
            motif_map_path=str(map_path),
        )


def test_map_mode_strips_whitespace_in_headers_and_fields(tmp_path):
    map_path = tmp_path / "motif_map.tsv"
    diff_path = tmp_path / "diff.tsv"

    map_path.write_text(
        " motif_name_in_diff_header \t matrix_id \t fbgns \t n_partners \t status \n"
        "  MA0010.1 br  \t  MA0010.1  \t  FBgn0000210 ; FBgn0000211  \t  2  \t  OK  \n"
        "   \t MA0099.1 \t FBgn0000999 \t 1 \t ok \n",
        encoding="utf-8",
    )
    diff_path.write_text(
        "rsid\t MA0010.1 br \n"
        "rs100\t0.42\n",
        encoding="utf-8",
    )

    adapter = MotifDiffAdapter(
        filepath=str(diff_path),
        label="tf_snp",
        taxon_id=7227,
        motif_map_path=str(map_path),
        variant_prefix="EVA:",
        gene_prefix="",
        write_properties=True,
    )
    assert "MA0010.1 br" in adapter.motifs
    assert "" not in adapter.motifs
    matrix_id, genes, n_partners, status = adapter.motifs["MA0010.1 br"]
    assert matrix_id == "MA0010.1"
    assert genes == ["FBgn0000210", "FBgn0000211"]
    assert n_partners == 2
    assert status == "ok"

    edges = list(adapter.get_edges())
    assert len(edges) == 2
    assert {(src, tgt) for src, tgt, _, _ in edges} == {
        ("EVA:rs100", "FBgn0000210"),
        ("EVA:rs100", "FBgn0000211"),
    }
    assert all(props["motif_id"] == "MA0010.1" for _, _, _, props in edges)


def test_map_mode_handles_empty_and_missing_fbgns_and_unmatched_keys(tmp_path):
    map_path = tmp_path / "motif_map.tsv"
    diff_path = tmp_path / "diff.tsv"

    # Row 2 omits trailing tab-separated columns so fbgns/n_partners/status are None.
    map_path.write_text(
        "motif_name_in_diff_header\tmatrix_id\tfbgns\tn_partners\tstatus\n"
        "MA0001.1 empty\tMA0001.1\t  ;  \t\tok\n"
        "MA0002.1 missing\tMA0002.1\n"
        "MA0003.1 valid\tMA0003.1\tFBgn0000300\t1\tok\n",
        encoding="utf-8",
    )
    diff_path.write_text(
        "rsid\tMA0001.1 empty\tMA0002.1 missing\tMA9999.1 unmatched\tMA0003.1 valid\n"
        "rs200\t0.5\t0.6\t0.7\t-0.8\n",
        encoding="utf-8",
    )

    adapter = MotifDiffAdapter(
        filepath=str(diff_path),
        label="tf_snp",
        taxon_id=7227,
        motif_map_path=str(map_path),
        variant_prefix="EVA:",
        gene_prefix="",
        write_properties=True,
    )
    assert adapter.motifs["MA0001.1 empty"][1] == []
    assert adapter.motifs["MA0002.1 missing"][1] == []

    edges = list(adapter.get_edges())
    assert len(edges) == 1
    src, tgt, label, props = edges[0]
    assert (src, tgt, label) == ("EVA:rs200", "FBgn0000300", "tf_snp")
    assert props["effect"] == "loss"
    assert props["motif_id"] == "MA0003.1"


@pytest.mark.parametrize("bad_status", sorted(MotifDiffAdapter.SKIP_STATUSES))
def test_map_mode_skips_all_skip_statuses(tmp_path, bad_status):
    map_path = tmp_path / "motif_map.tsv"
    diff_path = tmp_path / "diff.tsv"

    map_path.write_text(
        "motif_name_in_diff_header\tmatrix_id\tfbgns\tn_partners\tstatus\n"
        f"MA0001.1 skip\tMA0001.1\tFBgn0000001\t1\t{bad_status.upper()}\n"
        "MA0002.1 keep\tMA0002.1\tFBgn0000002\t1\tagree\n",
        encoding="utf-8",
    )
    diff_path.write_text(
        "rsid\tMA0001.1 skip\tMA0002.1 keep\n"
        "rs300\t0.9\t0.4\n",
        encoding="utf-8",
    )

    adapter = MotifDiffAdapter(
        filepath=str(diff_path),
        label="tf_snp",
        taxon_id=7227,
        motif_map_path=str(map_path),
        variant_prefix="EVA:",
        gene_prefix="",
        write_properties=True,
    )
    edges = list(adapter.get_edges())
    assert len(edges) == 1
    assert edges[0][1] == "FBgn0000002"


def test_human_hocomoco_mode_unchanged(tmp_path):
    diff_path = tmp_path / "human.diff"
    diff_path.write_text(
        "rsid\tCTCF_HUMAN.H11MO.0.A\n"
        "rs999\t0.55\n",
        encoding="utf-8",
    )

    adapter = MotifDiffAdapter(
        filepath=str(diff_path),
        label="tf_snp",
        hgnc_processor=MockHGNCProcessor(),
        write_properties=True,
    )
    edges = list(adapter.get_edges())
    assert len(edges) == 1
    src, tgt, label, props = edges[0]
    assert (src, tgt, label) == ("DBSNP:rs999", "ENSEMBL:ENSG00000102974", "tf_snp")
    assert props["effect"] == "gain"
    assert props["motif_id"] == "CTCF_HUMAN.H11MO.0.A"
    assert props["taxon_id"] == 9606
