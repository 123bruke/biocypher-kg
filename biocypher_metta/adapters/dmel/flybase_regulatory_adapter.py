"""
FlyBase regulatory-annotation adapter for *Drosophila melanogaster*.

Parses the whole-genome GFF3 from FlyBase and produces:

  - **Enhancer nodes** from ``regulatory_region`` entries whose ``Name=``
    contains "enhancer" and that carry an ``associated_genes=`` attribute.
  - **Enhancer → gene edges** linking each enhancer to its target gene(s)
    via the ``enhancer to gene association`` schema.
  - **Regulatory-region nodes** for non-TFBS regulatory features (insulator,
    protein_binding_site, regulatory_region, TSS).
  - **TFBS nodes** for distinct ``TF_binding_site`` intervals.
  - **Gene → TFBS binding edges** connecting ``bound_moiety`` genes to
    location-based TF_binding_site nodes.
  - **Regulatory feature → SO edges** typing each feature to its
    Sequence Ontology term.

Source: https://s3ftp.flybase.org/releases/FB2026_03/dmel_r6.69/gff/
"""

import gzip
import re
import tarfile
from contextlib import contextmanager
from io import TextIOWrapper
from pathlib import Path
from typing import Dict, Iterator, Optional, Set, TextIO

from biocypher_metta.adapters import Adapter
from biocypher_metta.adapters.helpers import build_regulatory_region_id

VALID_CHROMOSOMES: Set[str] = {"2L", "2R", "3L", "3R", "4", "X", "Y"}

# SO terms for the five regulatory feature types in scope.
SO_TERM_MAP: Dict[str, str] = {
    "TF_binding_site": "SO:0000235",
    "insulator": "SO:0000627",
    "protein_binding_site": "SO:0000410",
    "regulatory_region": "SO:0005836",
    "TSS": "SO:0000315",
}

# GFF3 attribute parser — semicolon-separated key=value pairs.
_ATTR_RE = re.compile(r"([^;=]+)=([^;]*)")


def _parse_attributes(attr_str: str) -> Dict[str, str]:
    """Parse a GFF3 attributes column into a dict."""
    return dict(_ATTR_RE.findall(attr_str))


def parse_regulatory_feature(line: str):
    """Parse a GFF3 row supported by both the adapter and the sample generator."""
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) < 9 or parts[0] not in VALID_CHROMOSOMES or parts[2] not in SO_TERM_MAP:
        return None
    attrs = _parse_attributes(parts[8])
    # Only TFBS nodes can be identified by coordinates alone.
    if parts[2] != "TF_binding_site" and not attrs.get("ID"):
        return None
    return parts[0], parts[1], parts[2], int(parts[3]), int(parts[4]), attrs


def is_enhancer(feat: str, attrs: Dict[str, str]) -> bool:
    """The case-sensitive FlyBase Name filter selects 121 enhancers in r6.69."""
    return (
        feat == "regulatory_region"
        and "enhancer" in attrs.get("Name", "")
        and bool(attrs.get("associated_genes"))
    )


def flybase_gene_ids(value: str) -> Iterator[str]:
    """Yield distinct gene IDs in record order from a comma-separated GFF attribute."""
    seen = set()
    for entry in value.split(","):
        gene_id = entry.rsplit(":", 1)[-1].strip()
        if gene_id not in seen and re.fullmatch(r"FBgn[0-9]+", gene_id):
            seen.add(gene_id)
            yield gene_id


def _parse_library(attrs: Dict[str, str]) -> Optional[str]:
    """Extract the library identifier (text after first ':') from ``library=``."""
    raw = attrs.get("library")
    if raw and ":" in raw:
        return raw.split(":", 1)[1]
    return raw


@contextmanager
def _open_gff3(filepath: str) -> Iterator[TextIO]:
    """Open plain GFF3, gzip text, or the tar archive FlyBase ships as .gff.gz."""
    if Path(filepath).suffix not in {".gz", ".tgz"}:
        with open(filepath, encoding="utf-8") as stream:
            yield stream
        return

    try:
        archive = tarfile.open(filepath, "r:gz")
    except tarfile.ReadError:
        with gzip.open(filepath, "rt", encoding="utf-8") as stream:
            yield stream
        return

    with archive:
        for member in archive:
            if member.isfile() and member.name.endswith((".gff", ".gff3")):
                with TextIOWrapper(archive.extractfile(member), encoding="utf-8") as stream:
                    yield stream
                return
        raise ValueError(f"No GFF file in FlyBase archive {filepath}")


class FlyBaseRegulatoryAdapter(Adapter):
    """
    Adapter for FlyBase whole-genome GFF3 regulatory annotations.

    Depending on the ``label`` parameter it emits different node/edge types:

    =============================================  ===================  ==========================
    label                                          get_nodes()          get_edges()
    =============================================  ===================  ==========================
    ``flybase_enhancer``                           enhancer nodes       —
    ``flybase_enhancer_gene``                      —                    enhancer → gene edges
    ``flybase_regulatory_region``                  reg-region nodes     —
    ``flybase_tfbs``                               TFBS nodes           —
    ``flybase_regulatory_region_so``               —                    reg-feature → SO edges
    ``flybase_gene_tfbs``                          —                    gene → TFBS edges
    =============================================  ===================  ==========================
    """

    COORDINATES = {
        "source_convention": "1-based closed",
        "source_assembly": "dm6",
        "start_offset": 0,
        "end_offset": 0,
        "note": "FlyBase whole-genome GFF3 (1-based closed coordinates)",
    }
    DMEL_ASSEMBLY = COORDINATES["source_assembly"]

    def __init__(
        self,
        write_properties,
        add_provenance,
        filepath: str,
        label: str = "flybase_enhancer",
        taxon_id: int = 7227,
    ):
        self.filepath = filepath
        self.label = label
        self.taxon_id = taxon_id

        self.source = "FlyBase"
        self.source_url = "https://flybase.org/"

        super().__init__(write_properties, add_provenance)

    def _tfbs_id(self, chrom: str, start: int, end: int) -> str:
        region_id = build_regulatory_region_id(chrom, start, end, self.DMEL_ASSEMBLY)
        return f"FLYBASE_TFBS:{region_id}"

    def _iter_features(self):
        """Yield (chr, source, feature_type, start, end, attrs_dict) tuples."""
        with _open_gff3(self.filepath) as fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    break
                feature = parse_regulatory_feature(line)
                if feature:
                    yield feature

    # ------------------------------------------------------------------
    #  Public API: get_nodes / get_edges
    # ------------------------------------------------------------------
    def get_nodes(self):
        if self.label == "flybase_enhancer":
            yield from self._enhancer_nodes()
        elif self.label == "flybase_regulatory_region":
            yield from self._regulatory_region_nodes()
        elif self.label == "flybase_tfbs":
            yield from self._tfbs_nodes()

    def get_edges(self):
        if self.label == "flybase_enhancer_gene":
            yield from self._enhancer_gene_edges()
        elif self.label == "flybase_gene_tfbs":
            yield from self._gene_tfbs_edges()
        elif self.label == "flybase_regulatory_region_so":
            yield from self._regulatory_feature_so_edges()

    # ------------------------------------------------------------------
    #  Enhancer nodes + enhancer → gene edges
    # ------------------------------------------------------------------
    def _enhancer_nodes(self):
        """
        Yield enhancer nodes for regulatory_region entries whose Name contains
        "enhancer" and that have an ``associated_genes`` attribute.
        """
        seen = set()
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if not is_enhancer(feat, attrs):
                continue

            fb_id = attrs["ID"]
            if fb_id in seen:
                continue
            seen.add(fb_id)

            enhancer_id = f"FlyBase:{fb_id}"
            props = {}
            if self.write_properties:
                props["chr"] = chrom
                props["start"] = start
                props["end"] = end
                props["name"] = attrs.get("Name", "")
                props["taxon_id"] = self.taxon_id
                if self.add_provenance:
                    props["source"] = self.source
                    props["source_url"] = self.source_url

            yield enhancer_id, "enhancer", props

    def _enhancer_gene_edges(self):
        """
        Yield enhancer → gene edges.  One edge per associated gene.
        ``associated_genes`` value format: ``gene_symbol:FBgnXXXXXXX``
        (comma-separated when multiple).
        """
        edge_label = "enhancer_gene"
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if not is_enhancer(feat, attrs):
                continue

            fb_id = attrs["ID"]
            enhancer_id = f"FlyBase:{fb_id}"

            for fbgn in flybase_gene_ids(attrs["associated_genes"]):
                gene_id = f"FlyBase:{fbgn}"
                props = {}
                if self.write_properties:
                    props["confirmed"] = True
                    props["taxon_id"] = self.taxon_id
                    if self.add_provenance:
                        props["source"] = self.source
                        props["source_url"] = self.source_url

                yield enhancer_id, gene_id, edge_label, props

    # ------------------------------------------------------------------
    #  Regulatory region nodes (excludes TF_binding_site and enhancers)
    # ------------------------------------------------------------------
    def _regulatory_region_nodes(self):
        """
        Yield regulatory_region nodes for non-TFBS and non-enhancer features.

        TF_binding_site entries are excluded (TFBS nodes use location-based
        IDs and a separate label).  Enhancer-qualifying regulatory_region
        entries are also excluded — they are emitted by ``_enhancer_nodes()``
        to avoid creating duplicate Neo4j nodes with the same FlyBase ID.
        """
        seen = set()
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if feat == "TF_binding_site" or is_enhancer(feat, attrs):
                continue

            fb_id = attrs["ID"]
            if fb_id in seen:
                continue
            seen.add(fb_id)

            node_id = f"FlyBase:{fb_id}"
            name = attrs.get("Name", "")
            library = _parse_library(attrs)

            props = {}
            if self.write_properties:
                props["chr"] = chrom
                props["start"] = start
                props["end"] = end
                props["name"] = name
                props["feature_type"] = feat
                props["so_term"] = SO_TERM_MAP.get(feat, "")
                props["taxon_id"] = self.taxon_id
                if library:
                    props["library"] = library
                if self.add_provenance:
                    props["source"] = self.source
                    props["source_url"] = self.source_url

            yield node_id, "regulatory_region", props

    def _tfbs_nodes(self):
        """Emit each interval once, using the first record for site properties."""
        node_label = "tfbs"
        seen = set()
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if feat != "TF_binding_site":
                continue

            node_id = self._tfbs_id(chrom, start, end)
            if node_id in seen:
                continue
            seen.add(node_id)

            props = {}
            if self.write_properties:
                props.update(chr=chrom, start=start, end=end, taxon_id=self.taxon_id)
                if attrs.get("ID"):
                    props["source_id"] = attrs["ID"]
                if self.add_provenance:
                    props.update(source=self.source, source_url=self.source_url)

            yield node_id, node_label, props

    def _gene_tfbs_edges(self):
        """Link each bound_moiety gene to the binding site's dm6 interval."""
        edge_label = "gene_tfbs"
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if feat != "TF_binding_site":
                continue

            tfbs_id = self._tfbs_id(chrom, start, end)

            props = {}
            if self.write_properties:
                # Neo4j CSV reserves source_id for the gene endpoint.
                if attrs.get("ID"):
                    props["tfbs_source_id"] = attrs["ID"]
                props["taxon_id"] = self.taxon_id
                if self.add_provenance:
                    props["source"] = self.source
                    props["source_url"] = self.source_url

            for fbgn in flybase_gene_ids(attrs.get("bound_moiety", "")):
                yield f"FlyBase:{fbgn}", tfbs_id, edge_label, props.copy()

    # ------------------------------------------------------------------
    #  Regulatory feature → sequence type edges
    # ------------------------------------------------------------------
    def _regulatory_feature_so_edges(self):
        """Link each emitted feature node to its Sequence Ontology term once."""
        seen = set()
        for chrom, _src, feat, start, end, attrs in self._iter_features():
            if feat == "TF_binding_site":
                node_id = self._tfbs_id(chrom, start, end)
                source = node_id
                edge_label = "tfbs_classified_as"
            else:
                node_id = f"FlyBase:{attrs['ID']}"
                label = "enhancer" if is_enhancer(feat, attrs) else "regulatory_region"
                source = (label, node_id)
                edge_label = "regulatory_feature_classified_as"

            if node_id in seen:
                continue
            seen.add(node_id)

            so_node_id = ("sequence_type", SO_TERM_MAP[feat].replace(":", "_"))

            props = {}
            if self.write_properties:
                props["taxon_id"] = self.taxon_id
                if self.add_provenance:
                    props["source"] = self.source
                    props["source_url"] = self.source_url

            yield source, so_node_id, edge_label, props
