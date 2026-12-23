# Author Abdulrahman S. Omar <xabush@singularitynet.io>
# Multi-species (hsa + dmel): December 2026

from biocypher_metta.adapters import Adapter
from biocypher_metta.adapters.helpers import check_genomic_location

# Human data (published TADMap consensus scaffold, GRCh38):
# https://cb.csail.mit.edu/cb/tadmap/
# https://cb.csail.mit.edu/tadmap/TADMap_scaffold_hs.bed
#
# D. melanogaster data (built in house, one TAD set per cell line, dm6):
#   tadmap/tad_geneset_dmel_Kc167_GSE89112.csv    (Eagen & Kornberg 2017, GEO GSE89112)
#   tadmap/tad_geneset_dmel_S2Rplus_GSE101317.csv (Wang et al. 2018, GEO GSE101317)
#   Build documentation: docs/knowledge-graph/tadmap-dmel.md
#   Unlike the human file, these are not consensus layouts: each TAD node carries the cell line
#   it was called in (biosample_stable_id, also the last field of its ID, and biosample_name).
#
# Input format (same for all species): optional '#' provenance lines, the header 'tad,genelist',
# then one row per TAD:  <n>|<chr>|<start>|<end>,<SYMBOL>|Ensembl:<gene id>|<xref>;...
#   human: 1|chr1|800000|1350000,SAMD11|Ensembl:ENSG00000187634|HGNC:SAMD11;...
#   dmel:  1|2L|7716|17449,l(2)gl|Ensembl:FBgn0002121|FlyBase:l(2)gl
# A TAD with no genes has an empty genelist.

# Assembly of each species' TAD sets; the TAD node ID carries it.
SUPPORTED_ASSEMBLY = {9606: 'GRCh38', 7227: 'dm6'}


class TADMapAdapter(Adapter):
    """
    Adapter for Topologically Associating Domain (TAD) data in TADMap gene-set format.
    TADs are contiguous segments of the genome whose elements are in frequent contact.

    Nodes: one `tad` node per TAD row. Edges: one gene -> tad edge per gene listed in the TAD.

    TAD node ID: SO:{chr}_{start}_{end}_{assembly}_{taxon_id}, plus _{biosample_stable_id} for the
    per-cell-line sets (dmel), e.g. SO:chr1_800001_1350000_GRCh38_9606, SO:2L_7717_17449_dm6_7227_FBtc0000150.
    Start is 1-based (see COORDINATES).

    biosample_stable_id selects a per-cell-line set (a key of BIOSAMPLES); leave it unset for the
    human TADMap consensus. It also selects the provenance (SOURCES, SOURCE_URLS).
    """
    # Coordinate convention of the source file(s); see README 'Genomic coordinates'.
    # Stored KG position = source position + offset.
    COORDINATES = {
        'source_convention': '0-based half-open',
        'source_assembly': {
            9606: 'GRCh38',
            7227: 'dm6',
        },
        'start_offset': 1,
        'end_offset': 0,
        'note': ('TAD BED coordinates embedded in the gene-set CSV: the TADMap scaffold (human); for dmel, '
                 'the GEO TAD calls lifted dm3 -> dm6 in house (docs/knowledge-graph/tadmap-dmel.md).'),
    }

    INDEX = {'loc_info': 0, 'genes': 1, 'chr': 1, 'start': 2, 'end': 3}

    # Per-cell-line TAD sets: FlyBase cell-line ID -> short name written on nodes and edges.
    BIOSAMPLES = {
        'FBtc0000001': 'kc167',
        'FBtc0000150': 's2rplus',
    }
    # Provenance, keyed by biosample_stable_id (None = the human TADMap consensus).
    SOURCES = {
        None: 'TADMap',
        'FBtc0000001': 'GEO GSE89112',
        'FBtc0000150': 'GEO GSE101317',
    }
    SOURCE_URLS = {
        None: 'https://cb.csail.mit.edu/cb/tadmap/',
        'FBtc0000001': 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89112',
        'FBtc0000150': 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE101317',
    }

    def __init__(self, filepath, write_properties, add_provenance, taxon_id, label,
                 biosample_stable_id=None, chr=None, start=None, end=None):
        """
        :param filepath: path to the TAD gene-set CSV
        :param taxon_id: NCBI taxon ID (a key of SUPPORTED_ASSEMBLY)
        :param label: 'tad' for nodes, 'in_tad_region' for edges
        :param biosample_stable_id: cell line of a per-cell-line set (a key of BIOSAMPLES, e.g. FBtc0000001);
                                    unset for the human consensus
        :param chr: chromosome filter (optional)
        :param start: start position filter (optional)
        :param end: end position filter (optional)
        """
        taxon_id = int(taxon_id)
        if taxon_id not in SUPPORTED_ASSEMBLY:
            raise ValueError(f"unsupported taxon_id {taxon_id}; supported: {sorted(SUPPORTED_ASSEMBLY)}")
        if biosample_stable_id is not None and biosample_stable_id not in TADMapAdapter.BIOSAMPLES:
            raise ValueError(f"unknown biosample_stable_id {biosample_stable_id!r}; known: {sorted(TADMapAdapter.BIOSAMPLES)}")
        self.filepath = filepath
        self.dataset = 'tad'
        self.source = TADMapAdapter.SOURCES[biosample_stable_id]
        self.source_url = TADMapAdapter.SOURCE_URLS[biosample_stable_id]

        self.chr = chr
        self.start = start
        self.end = end
        self.taxon_id = taxon_id
        self.label = label
        self.assembly = SUPPORTED_ASSEMBLY[taxon_id]
        self.biosample_stable_id = biosample_stable_id
        self.biosample_name = TADMapAdapter.BIOSAMPLES.get(biosample_stable_id)

        super(TADMapAdapter, self).__init__(write_properties, add_provenance)

    def _rows(self):
        """Yield (chr, start, end, genes_info) per TAD row; start is 1-based.
        Skips blank and '#' lines, then the header (the first other line)."""
        with open(self.filepath, 'r') as tad_file:
            header_seen = False
            for row in tad_file:
                row = row.strip()
                if not row or row.startswith('#'):
                    continue
                if not header_seen:
                    header_seen = True
                    continue
                fields = row.split(',', 1)
                loc_info = fields[TADMapAdapter.INDEX['loc_info']].split('|')
                chr = loc_info[TADMapAdapter.INDEX['chr']]
                start = int(loc_info[TADMapAdapter.INDEX['start']]) + 1  # BED 0-based start -> 1-based
                end = int(loc_info[TADMapAdapter.INDEX['end']])
                genes = fields[TADMapAdapter.INDEX['genes']] if len(fields) > 1 else ''
                yield chr, start, end, [g for g in genes.split(';') if g]

    def _tad_id(self, chr, start, end):
        tad_id = f"SO:{chr}_{start}_{end}_{self.assembly}_{self.taxon_id}"
        if self.biosample_stable_id:
            tad_id += f"_{self.biosample_stable_id}"
        return tad_id

    def get_nodes(self):
        """
        :return: generator of TAD nodes
        """
        for chr, start, end, _ in self._rows():
            if not check_genomic_location(self.chr, self.start, self.end, chr, start, end):
                continue
            _props = {}
            if self.write_properties:
                _props = {
                    'chr': chr,
                    'start': start,
                    'end': end,
                    'taxon_id': self.taxon_id,
                }
                if self.biosample_stable_id:
                    _props['biosample_stable_id'] = self.biosample_stable_id
                    _props['biosample_name'] = self.biosample_name
                if self.add_provenance:
                    _props['source'] = self.source
                    _props['source_url'] = self.source_url
            yield self._tad_id(chr, start, end), self.label, _props

    def get_edges(self):
        """
        :return: generator of gene -> TAD edges
        """
        for chr, start, end, genes_info in self._rows():
            if not check_genomic_location(self.chr, self.start, self.end, chr, start, end):
                continue
            genes = []
            for gene in genes_info:
                try:
                    gene_id = gene.split('|')[1].split(':')[1]
                except IndexError:
                    continue
                if self.taxon_id == 9606:
                    gene_id = gene_id.upper()   # FlyBase ids keep their case (FBgn), as the gene nodes do
                genes.append(f"{Adapter.CURIE_PREFIX[self.taxon_id]}:{gene_id}")

            tad_id = self._tad_id(chr, start, end)
            for gene in genes:
                _props = {'taxon_id': self.taxon_id}  # a new dict per edge
                if self.biosample_name:
                    _props['biosample_name'] = self.biosample_name
                if self.write_properties and self.add_provenance:
                    _props['source'] = self.source
                    _props['source_url'] = self.source_url
                yield gene, tad_id, self.label, _props
