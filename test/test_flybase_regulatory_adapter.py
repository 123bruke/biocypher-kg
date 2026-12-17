"""Tests for FlyBase regulatory nodes and their gene and Sequence Ontology edges."""

import csv
import gzip
import io
import tarfile
from pathlib import Path

import pytest
import yaml

from biocypher_metta.adapters.dmel.flybase_regulatory_adapter import (
    FlyBaseRegulatoryAdapter,
    _open_gff3,
)
from biocypher_metta.neo4j_csv_writer import Neo4jCSVWriter

# ---------------------------------------------------------------------------
#  Fixture: synthetic GFF3 data
# ---------------------------------------------------------------------------

SAMPLE_GFF3 = """\
##gff-version 3
##genome-build FlyBase r6.69
2L\tREDfly_CRMs\tregulatory_region\t5468\t5967\t.\t.\t.\tID=FBsf0000926668;Name=Unspecified_Kc167-AF_1;Dbxref=FlyBase:FBsf0000926668;library=REDfly_CRMs:FBlc0000493
2L\tREDfly_CRMs\tregulatory_region\t100000\t100500\t.\t.\t.\tID=FBsf0001111111;Name=test_enhancer_region;Dbxref=FlyBase:FBsf0001111111;library=REDfly_CRMs:FBlc0000493;associated_genes=sna:FBgn0003448
2L\tREDfly_CRMs\tregulatory_region\t200000\t200800\t.\t.\t.\tID=FBsf0002222222;Name=another_enhancer_dual;Dbxref=FlyBase:FBsf0002222222;associated_genes=Thor:FBgn0261560,pax:FBgn0004579
3R\tmE1_TFBS_sens\tTF_binding_site\t3272\t3476\t.\t.\t.\tID=FBsf0000226205;Name=TFBS_sens_011071;Dbxref=FlyBase:FBsf0000226205;library=mE1_TFBS_sens:FBlc0000315;bound_moiety=sens:FBgn0002573
3R\tFlyBase\tinsulator\t50000\t50500\t.\t.\t.\tID=FBsf0003333333;Name=test_insulator;Dbxref=FlyBase:FBsf0003333333;library=insulator_lib:FBlc0000100
X\tFlyBase\tTSS\t10000\t10001\t.\t+\t.\tID=FBsf0004444444;Name=test_TSS;Dbxref=FlyBase:FBsf0004444444
scaffold_123\tFlyBase\tregulatory_region\t100\t200\t.\t.\t.\tID=FBsf9999999999;Name=scaffold_should_be_skipped
"""


@pytest.fixture
def gff3_path(tmp_path):
    """Create a gzip-compressed GFF3 file (plain gzip, not tarball)."""
    path = tmp_path / "test_flybase.gff.gz"
    with gzip.open(str(path), "wt", encoding="utf-8") as f:
        f.write(SAMPLE_GFF3)
    return str(path)


def test_tar_member_and_archive_close_after_partial_read(tmp_path, monkeypatch):
    path = tmp_path / "flybase.gff.gz"
    with tarfile.open(path, "w:gz") as archive:
        data = SAMPLE_GFF3.encode()
        member = tarfile.TarInfo("release/dmel-all.gff")
        member.size = len(data)
        archive.addfile(member, io.BytesIO(data))

    archive = tarfile.open(path, "r:gz")
    monkeypatch.setattr(tarfile, "open", lambda *args, **kwargs: archive)
    with _open_gff3(path) as stream:
        assert stream.readline() == "##gff-version 3\n"
    assert stream.closed
    assert archive.closed


def test_archive_without_gff_fails_explicitly(tmp_path):
    path = tmp_path / "empty.gff.gz"
    with tarfile.open(path, "w:gz") as archive:
        archive.addfile(tarfile.TarInfo("README"))
    with pytest.raises(ValueError, match="GFF"):
        with _open_gff3(path):
            pass


def test_gff_open_propagates_io_errors(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise PermissionError("archive access denied")

    monkeypatch.setattr(tarfile, "open", fail)
    with pytest.raises(PermissionError, match="archive access denied"):
        with _open_gff3(tmp_path / "denied.gff.gz"):
            pass


def test_sample_filter_requires_all_gene_endpoints(tmp_path, gff3_path):
    from scripts.generate_connected_sample import filter_flybase_regulatory_gff

    gtf = tmp_path / "sample.gtf"
    gtf.write_text(
        '2L\tFlyBase\tgene\t1\t10\t.\t+\t.\tgene_id "FBgn0003448";\n'
        '2L\tFlyBase\tgene\t11\t20\t.\t+\t.\tgene_id "FBgn0261560";\n'
    )
    with gzip.open(gff3_path, "at") as handle:
        handle.write(
            "2L\tFlyBase\tTF_binding_site\t100\t105\t.\t.\t.\t"
            "ID=FBsf1;bound_moiety=sens:FBgn0002573,sna:FBgn0003448\n"
        )
    sample = tmp_path / "filtered.gff.gz"
    count = filter_flybase_regulatory_gff(gff3_path, sample, gtf)
    with gzip.open(sample, "rt") as handle:
        filtered = handle.read()
    assert count == 4
    assert filtered.startswith("##gff-version 3\n##genome-build FlyBase r6.69\n")
    assert "test_enhancer_region" in filtered
    assert "another_enhancer_dual" not in filtered
    assert "TF_binding_site" not in filtered
    assert "scaffold_123" not in filtered


def test_regulatory_sample_is_connected():
    root = Path(__file__).resolve().parents[1]
    config = yaml.safe_load((root / "config/dmel/dmel_adapters_config_sample.yaml").read_text())
    sample = root / config["input_dir"]
    gtf = sample / config["gencode_gene"]["adapter"]["args"]["filepath"]
    with gzip.open(gtf, "rt") as handle:
        genes = {
            "FlyBase:" + line.split('gene_id "')[1].split('"')[0]
            for line in handle if "\tgene\t" in line
        }

    nodes, edges = {}, {}
    for entry in config.values():
        if not isinstance(entry, dict) or entry.get("outdir") != "flybase_regulatory":
            continue
        args = entry["adapter"]["args"].copy()
        args["filepath"] = sample / args["filepath"]
        adapter = FlyBaseRegulatoryAdapter(True, True, **args)
        if entry["nodes"]:
            for node_id, label, _ in adapter.get_nodes():
                nodes[node_id] = label
        if entry["edges"]:
            for source, target, label, _ in adapter.get_edges():
                edges.setdefault(label, []).append((source, target))

    assert set(nodes.values()) == {"enhancer", "regulatory_region", "tfbs"}
    schema = yaml.safe_load((root / "data_source_schemas/dmel/FlyBase.yaml").read_text())
    assert set(nodes.values()) <= {node["input_label"] for node in schema["nodes"].values()}
    assert set(edges) <= {edge["input_label"] for edge in schema["relationships"].values()}
    for enhancer, gene in edges["enhancer_gene"]:
        assert nodes[enhancer] == "enhancer" and gene in genes
    for gene, site in edges["gene_tfbs"]:
        assert gene in genes and nodes[site] == "tfbs"
    classified = edges["regulatory_feature_classified_as"] + edges["tfbs_classified_as"]
    assert {s[1] if isinstance(s, tuple) else s for s, _ in classified} == set(nodes)
    assert {t[1] for _, t in classified} == {
        "SO_0000235", "SO_0000627", "SO_0000410", "SO_0005836", "SO_0000315",
    }


# ---------------------------------------------------------------------------
#  Tests: Enhancer nodes
# ---------------------------------------------------------------------------


class TestEnhancerNodes:
    def test_capitalized_enhancer_remains_a_regulatory_region(self, tmp_path):
        path = tmp_path / "regions.gff"
        path.write_text(
            "2L\tREDfly_CRMs\tregulatory_region\t15731038\t15733081\t.\t.\t.\t"
            "ID=FBsf0000435800;Name=CycE_Enhancer;associated_genes=CycE:FBgn0010382\n"
        )
        regions = FlyBaseRegulatoryAdapter(False, False, path, label="flybase_regulatory_region")
        enhancers = FlyBaseRegulatoryAdapter(False, False, path, label="flybase_enhancer")
        links = FlyBaseRegulatoryAdapter(False, False, path, label="flybase_enhancer_gene")
        assert list(regions.get_nodes()) == [("FlyBase:FBsf0000435800", "regulatory_region", {})]
        assert not list(enhancers.get_nodes())
        assert not list(links.get_edges())

    def test_enhancer_nodes_emitted(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=gff3_path,
            label="flybase_enhancer",
        )
        nodes = list(adapter.get_nodes())
        # Only entries with "enhancer" in Name AND associated_genes should be emitted.
        assert len(nodes) == 2
        ids = {n[0] for n in nodes}
        assert "FlyBase:FBsf0001111111" in ids
        assert "FlyBase:FBsf0002222222" in ids

    def test_enhancer_node_properties(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=gff3_path,
            label="flybase_enhancer",
        )
        nodes = list(adapter.get_nodes())
        node = [n for n in nodes if n[0] == "FlyBase:FBsf0001111111"][0]
        assert node[1] == "enhancer"
        assert node[2]["chr"] == "2L"
        assert node[2]["start"] == 100000
        assert node[2]["end"] == 100500
        assert node[2]["name"] == "test_enhancer_region"
        assert node[2]["source"] == "FlyBase"

    def test_non_enhancer_regulatory_region_excluded(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_enhancer",
        )
        nodes = list(adapter.get_nodes())
        ids = {n[0] for n in nodes}
        # FBsf0000926668 has no "enhancer" in Name
        assert "FlyBase:FBsf0000926668" not in ids


# ---------------------------------------------------------------------------
#  Tests: Enhancer → gene edges
# ---------------------------------------------------------------------------


class TestEnhancerGeneEdges:
    def test_enhancer_gene_edges(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_enhancer_gene",
        )
        edges = list(adapter.get_edges())
        # FBsf0001111111 → 1 gene, FBsf0002222222 → 2 genes = 3 edges
        assert len(edges) == 3

    def test_edge_targets_correct(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_enhancer_gene",
        )
        edges = list(adapter.get_edges())
        targets = {e[1] for e in edges}
        assert "FlyBase:FBgn0003448" in targets  # sna
        assert "FlyBase:FBgn0261560" in targets  # Thor
        assert "FlyBase:FBgn0004579" in targets  # pax

    def test_confirmed_property(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_enhancer_gene",
        )
        edges = list(adapter.get_edges())
        for edge in edges:
            assert edge[3]["confirmed"] is True


# ---------------------------------------------------------------------------
#  Tests: Regulatory region nodes (non-TFBS, non-enhancer)
# ---------------------------------------------------------------------------


class TestRegulatoryRegionNodes:
    def test_regulatory_region_nodes(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=gff3_path,
            label="flybase_regulatory_region",
        )
        nodes = list(adapter.get_nodes())
        ids = {n[0] for n in nodes}
        # Should include: 1 plain regulatory_region + 1 insulator + 1 TSS = 3
        # Should NOT include: TFBS, scaffold, or enhancer-qualifying entries
        assert len(nodes) == 3
        assert "FlyBase:FBsf0000926668" in ids   # plain regulatory_region
        assert "FlyBase:FBsf0003333333" in ids    # insulator
        assert "FlyBase:FBsf0004444444" in ids    # TSS
        # scaffold should be excluded
        assert "FlyBase:FBsf9999999999" not in ids
        # enhancers should NOT appear here (emitted by _enhancer_nodes)
        assert "FlyBase:FBsf0001111111" not in ids
        assert "FlyBase:FBsf0002222222" not in ids

    def test_library_property(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_regulatory_region",
        )
        nodes = list(adapter.get_nodes())
        insulator = [n for n in nodes if n[0] == "FlyBase:FBsf0003333333"][0]
        assert insulator[2]["library"] == "FBlc0000100"
        assert insulator[2]["feature_type"] == "insulator"
        assert insulator[2]["so_term"] == "SO:0000627"


class TestTfbsNodes:
    def test_tfbs_properties(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(True, True, gff3_path, label="flybase_tfbs")
        [(node_id, label, props)] = adapter.get_nodes()
        assert node_id == "FLYBASE_TFBS:3R_3272_3476_dm6"
        assert label == "tfbs"
        assert props == {
            "chr": "3R",
            "start": 3272,
            "end": 3476,
            "taxon_id": 7227,
            "source_id": "FBsf0000226205",
            "source": "FlyBase",
            "source_url": "https://flybase.org/",
        }

    def test_shared_site_preserves_each_gene_binding(self, tmp_path):
        path = tmp_path / "shared.gff"
        path.write_text(
            "2L\tFlyBase\tTF_binding_site\t100\t120\t.\t.\t.\tID=FBsf1;bound_moiety=a:FBgn1\n"
            "2L\tFlyBase\tTF_binding_site\t100\t120\t.\t.\t.\tID=FBsf2;bound_moiety=b:FBgn2\n"
        )
        nodes = FlyBaseRegulatoryAdapter(True, False, path, label="flybase_tfbs")
        bindings = FlyBaseRegulatoryAdapter(True, False, path, label="flybase_gene_tfbs")
        ontology = FlyBaseRegulatoryAdapter(True, False, path, label="flybase_regulatory_region_so")
        site = "FLYBASE_TFBS:2L_100_120_dm6"
        [(node_id, _, props)] = nodes.get_nodes()
        assert node_id == site
        assert props["source_id"] == "FBsf1"
        assert "source" not in props
        assert [edge[0] for edge in ontology.get_edges()] == [site]
        assert [(s, t, p["tfbs_source_id"]) for s, t, _, p in bindings.get_edges()] == [
            ("FlyBase:FBgn1", site, "FBsf1"),
            ("FlyBase:FBgn2", site, "FBsf2"),
        ]

    def test_sites_without_id_or_bound_gene(self, tmp_path):
        path = tmp_path / "unnamed.gff"
        path.write_text(
            "2L\tFlyBase\tTF_binding_site\t100\t120\t.\t.\t.\t.\n"
            "2L\tFlyBase\tTF_binding_site\t200\t220\t.\t.\t.\t.\n"
        )
        nodes = FlyBaseRegulatoryAdapter(False, False, path, label="flybase_tfbs")
        ontology = FlyBaseRegulatoryAdapter(False, False, path, label="flybase_regulatory_region_so")
        ids = ["FLYBASE_TFBS:2L_100_120_dm6", "FLYBASE_TFBS:2L_200_220_dm6"]
        assert list(nodes.get_nodes()) == [(site, "tfbs", {}) for site in ids]
        assert [edge[0] for edge in ontology.get_edges()] == ids


class TestGeneTfbsEdges:
    def test_multiple_bound_genes_share_one_site(self, tmp_path):
        path = tmp_path / "multiple.gff"
        path.write_text(
            "2L\tmE1_TFBS_HSA\tTF_binding_site\t4980\t6482\t.\t.\t.\t"
            "ID=FBsf0000343845;bound_moiety=gt:FBgn0001150,twi:FBgn0003900,"
            "invalid,FBgn0288966,gt:FBgn0001150\n"
        )
        adapter = FlyBaseRegulatoryAdapter(True, True, path, label="flybase_gene_tfbs")
        edges = list(adapter.get_edges())
        assert [edge[0] for edge in edges] == [
            "FlyBase:FBgn0001150", "FlyBase:FBgn0003900", "FlyBase:FBgn0288966",
        ]
        for _, site, label, props in edges:
            assert site == "FLYBASE_TFBS:2L_4980_6482_dm6"
            assert label == "gene_tfbs"
            assert props["tfbs_source_id"] == "FBsf0000343845"

    def test_gene_tfbs_edges(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=gff3_path,
            label="flybase_gene_tfbs",
        )
        edges = list(adapter.get_edges())
        assert len(edges) == 1
        edge = edges[0]
        assert edge[0] == "FlyBase:FBgn0002573"  # sens gene
        assert adapter.COORDINATES["source_assembly"] == "dm6"
        assert edge[1] == "FLYBASE_TFBS:3R_3272_3476_dm6"
        assert edge[2] == "gene_tfbs"
        assert edge[3]["tfbs_source_id"] == "FBsf0000226205"


# ---------------------------------------------------------------------------
#  Tests: Regulatory feature → SO edges (classified_as)
# ---------------------------------------------------------------------------


class TestRegulatoryFeatureSOEdges:
    def test_missing_flybase_ids_do_not_create_empty_endpoints(self, tmp_path):
        path = tmp_path / "missing.gff"
        path.write_text(
            "2L\tFlyBase\tinsulator\t100\t120\t.\t.\t.\t.\n"
            "2L\tFlyBase\tregulatory_region\t200\t220\t.\t.\t.\tName=enhancer;associated_genes=a:FBgn1\n"
        )
        for label in (
            "flybase_regulatory_region",
            "flybase_enhancer",
            "flybase_enhancer_gene",
            "flybase_regulatory_region_so",
        ):
            adapter = FlyBaseRegulatoryAdapter(True, False, path, label=label)
            assert not list(adapter.get_nodes())
            assert not list(adapter.get_edges())

    def test_so_edges(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_regulatory_region_so",
        )
        edges = list(adapter.get_edges())
        # All unique features across ALL types:
        # 3 regulatory_regions + 1 insulator + 1 TSS + 1 TFBS = 6
        assert len(edges) == 6
        # Check the edge labels
        edge_labels = {e[2] for e in edges}
        assert edge_labels == {"regulatory_feature_classified_as", "tfbs_classified_as"}
        # Check SO term targets
        so_targets = {e[1][1] if isinstance(e[1], tuple) else e[1] for e in edges}
        assert "SO_0005836" in so_targets  # regulatory_region
        assert "SO_0000627" in so_targets  # insulator
        assert "SO_0000315" in so_targets  # TSS
        assert "SO_0000235" in so_targets  # TF_binding_site

    def test_tfbs_so_edge_uses_dm6(self, gff3_path):
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_regulatory_region_so",
        )
        edges = list(adapter.get_edges())
        tfbs_edges = [e for e in edges if e[1] == ("sequence_type", "SO_0000235")]
        assert len(tfbs_edges) == 1
        assert tfbs_edges[0][0] == "FLYBASE_TFBS:3R_3272_3476_dm6"


@pytest.mark.filterwarnings("ignore:The 'preferred_id' field in schema config entry:DeprecationWarning")
def test_neo4j_regulatory_endpoints(tmp_path, gff3_path):
    config = Path(__file__).resolve().parents[1] / "config"
    schema = yaml.safe_load((config / "primer_schema_config.yaml").read_text())
    schema.update(yaml.safe_load((config / "dmel/dmel_schema_config.yaml").read_text()))
    schema_path = tmp_path / "schema.yaml"
    schema_path.write_text(yaml.safe_dump(schema, sort_keys=False))
    writer = Neo4jCSVWriter(str(schema_path), str(config / "biocypher_config.yaml"), tmp_path)
    for label in ("flybase_enhancer", "flybase_regulatory_region", "flybase_tfbs"):
        adapter = FlyBaseRegulatoryAdapter(True, True, gff3_path, label=label)
        writer.write_nodes(adapter.get_nodes())
    for label in ("flybase_regulatory_region_so", "flybase_gene_tfbs"):
        adapter = FlyBaseRegulatoryAdapter(True, True, gff3_path, label=label)
        writer.write_edges(adapter.get_edges())

    def rows(filename):
        with (tmp_path / filename).open() as handle:
            return list(csv.DictReader(handle, delimiter="|"))

    for label in ("enhancer", "regulatory_region", "tfbs"):
        nodes = rows(f"nodes_{label}.csv")
        edges = rows(f"edges_{label}_classified_as_sequence_type.csv")
        assert sorted(e["source_id"] for e in edges) == sorted(n["id"] for n in nodes)

    [binding] = rows("edges_gene_binds_to_tfbs.csv")
    [site] = rows("nodes_tfbs.csv")
    assert binding["source_id"] == "FBGN0002573"
    assert binding["tfbs_source_id"] == site["source_id"] == "FBsf0000226205"
    assert binding["target_id"] == site["id"] == "3R_3272_3476_DM6"


# ---------------------------------------------------------------------------
#  Tests: Scaffold filtering
# ---------------------------------------------------------------------------


class TestScaffoldFiltering:
    def test_scaffold_excluded(self, gff3_path):
        """Entries on numeric scaffold IDs should be excluded."""
        adapter = FlyBaseRegulatoryAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gff3_path,
            label="flybase_regulatory_region",
        )
        nodes = list(adapter.get_nodes())
        ids = {n[0] for n in nodes}
        assert "FlyBase:FBsf9999999999" not in ids
