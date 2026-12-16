"""EPD promoter chromosome names follow each species' KG convention.

EPDnew BED files use UCSC names (chr2L). For the fly, the rest of the KG
(Ensembl GTF genes, FlyBase, EnhancerAtlas) uses FlyBase names (2L), so the
EPD adapter drops the prefix for taxon 7227 and keeps it for every other species.
"""
from pathlib import Path

import pytest

from biocypher_metta.adapters.epd_adapter import EPDAdapter, SUPPORTED_ASSEMBLY

SAMPLES_DIR = Path(__file__).resolve().parent.parent / "samples"


class _MockHGNCProcessor:
    def load_or_update(self):
        pass

    def get_ensembl_id(self, symbol):
        return f"ENSG_{symbol}"


class _MockGeneSymbolProcessor:
    def load_or_update(self):
        pass

    def get_ensembl_gene(self, symbol):
        return f"FBgn_{symbol}"


def _adapter(species, bed, taxon_id, label, **kwargs):
    if taxon_id == 9606:
        kwargs["hgnc_processor"] = _MockHGNCProcessor()
    else:
        kwargs["gene_symbol_processor"] = _MockGeneSymbolProcessor()
    return EPDAdapter(
        filepath=str(SAMPLES_DIR / species / "epd" / bed),
        label=label,
        taxon_id=taxon_id,
        assembly=SUPPORTED_ASSEMBLY[taxon_id],
        write_properties=True,
        add_provenance=True,
        **kwargs,
    )


def test_dmel_promoters_use_flybase_chromosome_names():
    nodes = list(_adapter("dmel", "Dm_EPDnew.bed.gz", 7227, "promoter").get_nodes())
    assert nodes
    for node_id, _label, props in nodes:
        assert not props["chr"].startswith("chr")
        # the assembly suffix is #373's business; only the chromosome part is checked here
        assert node_id.startswith(f"EPD:{props['chr']}_{props['start']}_{props['end']}_")
        assert not node_id.startswith("EPD:chr")


def test_dmel_edges_use_the_same_promoter_ids_as_nodes():
    node_ids = {n[0] for n in _adapter("dmel", "Dm_EPDnew.bed.gz", 7227, "promoter").get_nodes()}
    edges = list(_adapter("dmel", "Dm_EPDnew.bed.gz", 7227, "promoter_gene",
                          type="promoter to gene association").get_edges())
    assert edges
    assert {e[0] for e in edges} <= node_ids


def test_dmel_location_filter_uses_flybase_names():
    adapter = _adapter("dmel", "Dm_EPDnew.bed.gz", 7227, "promoter", chr="2L")
    nodes = list(adapter.get_nodes())
    assert nodes
    assert {props["chr"] for _id, _label, props in nodes} == {"2L"}


@pytest.mark.parametrize("species,bed,taxon_id", [
    ("hsa", "Hs_EPDnew.bed.gz", 9606),
    ("mmu", "Mm_EPDnew.bed.gz", 10090),
])
def test_other_species_keep_the_chr_prefix(species, bed, taxon_id):
    nodes = list(_adapter(species, bed, taxon_id, "promoter").get_nodes())
    assert nodes
    assert all(props["chr"].startswith("chr") for _id, _label, props in nodes)
    assert all(node_id.startswith("EPD:chr") for node_id, _label, _props in nodes)
