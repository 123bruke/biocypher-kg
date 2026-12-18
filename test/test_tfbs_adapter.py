"""Tests for TfbsAdapter (UCSC human and ENCODE modERN dmel modes)."""

import gzip
from math import log10
import pytest
import sys
from pathlib import Path
from unittest.mock import MagicMock

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from biocypher_metta.adapters.tfbs_adapter import TfbsAdapter

SAMPLES_DIR = ROOT / 'samples'
HUMAN_SAMPLE = str(SAMPLES_DIR / 'hsa' / 'tfbs' / 'encRegTfbsClustered.txt.gz')
DMEL_SAMPLE = str(SAMPLES_DIR / 'dmel' / 'tfbs' / 'sample_modern_dmel_tfbs.tsv')
DMEL_TF_MAP = str(SAMPLES_DIR / 'dmel' / 'tfbs' / 'sample_modern_tf_fbgn_map.tsv')


def _make_mock_hgnc():
    mock = MagicMock()
    mapping = {
        'POLR2A': 'ENSG00000181222',
        'RAD21': 'ENSG00000164754',
        'ARID1B': 'ENSG00000049618',
        'NCOR1': 'ENSG00000141027',
        'HDAC1': 'ENSG00000116478',
    }
    mock.get_ensembl_id.side_effect = lambda name: mapping.get(name)
    return mock


class TestHumanUCSCMode:
    """Verify that the default human/UCSC behavior is unchanged."""

    @pytest.fixture()
    def adapter_nodes(self):
        return TfbsAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=HUMAN_SAMPLE,
            label='tfbs',
            taxon_id=9606,
            hgnc_processor=_make_mock_hgnc(),
        )

    @pytest.fixture()
    def adapter_edges(self):
        return TfbsAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=HUMAN_SAMPLE,
            label='gene_tfbs',
            taxon_id=9606,
            hgnc_processor=_make_mock_hgnc(),
        )

    def test_nodes_emitted(self, adapter_nodes):
        nodes = list(adapter_nodes.get_nodes())
        assert len(nodes) > 0, "Should emit at least one node"

    def test_node_id_format(self, adapter_nodes):
        node_id, label, props = next(iter(adapter_nodes.get_nodes()))
        assert node_id.startswith('ENCODE_TFBS:'), f"Got {node_id}"
        assert 'GRCh38' in node_id, "Human nodes must use GRCh38 assembly"

    def test_node_label(self, adapter_nodes):
        _, label, _ = next(iter(adapter_nodes.get_nodes()))
        assert label == 'tfbs'

    def test_node_properties(self, adapter_nodes):
        _, _, props = next(iter(adapter_nodes.get_nodes()))
        assert 'chr' in props
        assert 'start' in props
        assert 'end' in props
        assert props['taxon_id'] == '9606'
        assert props['source'] == 'ENCODE'
        assert 'genome.ucsc.edu' in props['source_url']

    def test_edges_emitted(self, adapter_edges):
        edges = list(adapter_edges.get_edges())
        assert len(edges) > 0, "Should emit at least one edge"

    def test_edge_format(self, adapter_edges):
        gene_id, tfbs_id, label, props = next(iter(adapter_edges.get_edges()))
        assert gene_id.startswith('ENSEMBL:ENSG'), f"Got {gene_id}"
        assert tfbs_id.startswith('ENCODE_TFBS:')
        assert label == 'gene_tfbs'

    def test_edge_score_normalized(self, adapter_edges):
        """Human scores should be divided by 1000."""
        _, _, _, props = next(iter(adapter_edges.get_edges()))
        assert 'score' in props
        # Original sample scores are 92–275; dividing by 1000 gives < 1
        assert props['score'] < 1.0, f"Expected normalized score < 1, got {props['score']}"

    def test_unmapped_tf_skipped(self, adapter_edges):
        """TFs that HGNC can't map should not produce edges."""
        edges = list(adapter_edges.get_edges())
        gene_ids = {e[0] for e in edges}
        # All gene IDs should start with ENSEMBL:
        for gid in gene_ids:
            assert gid.startswith('ENSEMBL:'), f"Unexpected gene ID format: {gid}"

    def test_default_input_format(self, adapter_nodes):
        assert adapter_nodes.input_format == 'ucsc_cluster'


@pytest.mark.parametrize(('kwargs', 'field'), [
    ({'input_format': 'modern'}, 'input_format'),
    ({'input_format': 'modern_tsv'}, 'tf_map_path'),
    ({'input_format': 'modern_tsv', 'tf_map_path': DMEL_TF_MAP, 'score_transform': 'rank'}, 'score_transform'),
    ({'input_format': 'ucsc_cluster', 'score_column': 'signalValue'}, 'score_column'),
])
def test_invalid_configuration(kwargs, field):
    with pytest.raises(ValueError, match=field):
        TfbsAdapter(True, False, DMEL_SAMPLE, **kwargs)


@pytest.mark.parametrize(('method', 'score_column', 'missing'), [
    ('get_nodes', 'score', 'end'),
    ('get_edges', 'signalvalue', 'signalvalue'),
])
def test_missing_column_in_header(tmp_path, method, score_column, missing):
    path = tmp_path / 'peaks.tsv'
    columns = ['chr', 'start', 'end', 'tf', 'score', 'signalValue']
    path.write_text('\t'.join(col for col in columns if col != missing) + '\n')
    adapter = TfbsAdapter(True, False, str(path), input_format='modern_tsv',
                          tf_map_path=DMEL_TF_MAP, score_column=score_column)
    with pytest.raises(ValueError, match=rf'peaks\.tsv: missing column.*{missing}'):
        list(getattr(adapter, method)())


class TestDmelModernMode:
    """Verify dmel/modERN TSV behavior."""

    @pytest.fixture()
    def adapter_nodes(self):
        return TfbsAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=DMEL_SAMPLE,
            label='tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
            source='ENCODE modERN',
            source_url='https://www.encodeproject.org/',
        )

    @pytest.fixture()
    def adapter_edges(self):
        return TfbsAdapter(
            write_properties=True,
            add_provenance=True,
            filepath=DMEL_SAMPLE,
            label='gene_tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
            source='ENCODE modERN',
            source_url='https://www.encodeproject.org/',
        )

    def test_nodes_count(self, adapter_nodes):
        nodes = list(adapter_nodes.get_nodes())
        assert len(nodes) == 6

    def test_node_id_format(self, adapter_nodes):
        node_id, _, _ = next(iter(adapter_nodes.get_nodes()))
        # The first peak starts at 5000 in the zero-based source coordinates.
        assert node_id == 'ENCODE_TFBS:2L_5001_5400_dm6', f"Got {node_id}"

    def test_node_label(self, adapter_nodes):
        _, label, _ = next(iter(adapter_nodes.get_nodes()))
        assert label == 'tfbs'

    def test_node_properties(self, adapter_nodes):
        _, _, props = next(iter(adapter_nodes.get_nodes()))
        assert props['chr'] == '2L'
        assert props['start'] == 5001
        assert props['end'] == 5400
        assert props['taxon_id'] == '7227'
        assert props['source'] == 'ENCODE modERN'
        assert props['source_url'] == 'https://www.encodeproject.org/'

    def test_edges_count(self, adapter_edges):
        # Five TFs map to genes. CG6854 maps to two, giving six edges.
        edges = list(adapter_edges.get_edges())
        assert len(edges) == 6

    def test_edge_gene_id_format(self, adapter_edges):
        gene_id, _, _, _ = next(iter(adapter_edges.get_edges()))
        assert gene_id.startswith('FlyBase:FBgn'), f"Got {gene_id}"

    def test_first_edge_details(self, adapter_edges):
        gene_id, tfbs_id, label, props = next(iter(adapter_edges.get_edges()))
        assert gene_id == 'FlyBase:FBgn0000463'
        assert tfbs_id == 'ENCODE_TFBS:2L_5001_5400_dm6'
        assert label == 'gene_tfbs'

    def test_multi_gene_tf_produces_multiple_edges(self, adapter_edges):
        """CG6854 maps to FBgn0266441 and FBgn0266452 and emits one edge per gene."""
        edges = list(adapter_edges.get_edges())
        cg6854_edges = [e for e in edges if 'FBgn0266441' in e[0] or 'FBgn0266452' in e[0]]
        assert len(cg6854_edges) == 2
        gene_ids = {e[0] for e in cg6854_edges}
        assert gene_ids == {'FlyBase:FBgn0266441', 'FlyBase:FBgn0266452'}

    def test_unmapped_tf_skipped(self, adapter_edges):
        edges = list(adapter_edges.get_edges())
        gene_ids = {e[0] for e in edges}
        assert all('unmapped' not in gid for gid in gene_ids)

    def test_edge_score_raw(self, adapter_edges):
        _, _, _, props = next(iter(adapter_edges.get_edges()))
        assert props['score'] == 142.0

    def test_edge_provenance(self, adapter_edges):
        _, _, _, props = next(iter(adapter_edges.get_edges()))
        assert props['source'] == 'ENCODE modERN'
        assert props['source_url'] == 'https://www.encodeproject.org/'

    def test_score_transform_log10(self):
        adapter = TfbsAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=DMEL_SAMPLE,
            label='gene_tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
            score_column='signalValue',
            score_transform='log10',
        )
        _, _, _, props = next(iter(adapter.get_edges()))
        assert props['score'] == pytest.approx(log10(8.5))

    def test_strongest_signal_per_gene_and_site(self, tmp_path):
        tf_map = tmp_path / 'genes.tsv'
        tf_map.write_text('CG3407\tFBgn1;FBgn2\nalias\tFBgn1\n')
        peaks = tmp_path / 'peaks.tsv'
        peaks.write_text(
            'chr\tstart\tend\ttf\tscore\tsignalValue\n'
            '2L\t160445\t162488\tCG3407\t900\t1471.17\n'
            '2L\t160445\t162489\talias\t100\t10\n'
            '2L\t160445\t162488\talias\t0\t23641.96\n'
            '2L\t160445\t162488\tCG3407\t999\t5\n'
            '2R\t160445\t162488\tCG3407\t0\t50000\n'
        )
        args = dict(filepath=str(peaks), input_format='modern_tsv', tf_map_path=str(tf_map),
                    assembly='dm6', gene_prefix='FlyBase', chr='2L', label='gene_tfbs')
        adapter = TfbsAdapter(True, True, score_column='signalValue', score_transform='log10', **args)
        edges = list(adapter.get_edges())
        site = 'ENCODE_TFBS:2L_160446_162488_dm6'
        other = 'ENCODE_TFBS:2L_160446_162489_dm6'
        assert [(gene, target, props['score']) for gene, target, _, props in edges] == [
            ('FlyBase:FBgn1', site, pytest.approx(log10(23641.96))),
            ('FlyBase:FBgn2', site, pytest.approx(log10(1471.17))),
            ('FlyBase:FBgn1', other, 1.0),
        ]
        # A different output column still comes from the row with the highest signal.
        raw = TfbsAdapter(True, False, **args)
        assert [props['score'] for *_, props in raw.get_edges()] == [0.0, 900.0, 100.0]

    def test_repeated_peaks_keep_distinct_genes_and_sites(self, tmp_path):
        path = tmp_path / 'peaks.tsv'
        path.write_text(
            'chr\tstart\tend\ttf\tsignalValue\n'
            '2L\t5\t10\tdl\t0\n'
            '2L\t12\t15\tdl\t0\n'
            '2L\t12\t15\tdl\t1\n'
            '2L\t12\t15\tdl\t-1\n'
            '2L\t5\t10\tCG6854\t-1\n'
        )
        adapter = TfbsAdapter(True, False, str(path), input_format='modern_tsv',
                              tf_map_path=DMEL_TF_MAP, assembly='dm6', gene_prefix='FlyBase',
                              score_column='signalValue', score_transform='log10')
        first, second = [node[0] for node in adapter.get_nodes()]
        assert first != second
        assert [(gene, site, props['score']) for gene, site, _, props in adapter.get_edges()] == [
            ('FlyBase:FBgn0000463', first, None),
            ('FlyBase:FBgn0000463', second, 0.0),
            ('FlyBase:FBgn0266441', first, None),
            ('FlyBase:FBgn0266452', first, None),
        ]

    def test_edge_filter_skips_scores_outside_region(self, tmp_path):
        peaks = tmp_path / 'peaks.tsv'
        peaks.write_text(
            'chr\tstart\tend\ttf\tsignalValue\n'
            '2L\t5\t10\tdl\t8.5\n'
            '2L\t12\t15\tdl\tinvalid\n'
        )
        args = dict(filepath=str(peaks), input_format='modern_tsv', tf_map_path=DMEL_TF_MAP,
                    assembly='dm6', gene_prefix='FlyBase', taxon_id=7227, label='gene_tfbs',
                    score_column='signalValue', chr='2L')
        filtered = TfbsAdapter(True, False, start=6, end=10, **args)
        edge, = filtered.get_edges()
        assert edge[1] == 'ENCODE_TFBS:2L_6_10_dm6'
        assert edge[3]['score'] == 8.5

        with pytest.raises(ValueError, match='invalid'):
            list(TfbsAdapter(True, False, **args).get_edges())

    def test_chr_filter(self):
        adapter = TfbsAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=DMEL_SAMPLE,
            label='tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
            chr='2L',
        )
        nodes = list(adapter.get_nodes())
        assert len(nodes) == 2
        for _, _, props in nodes:
            assert props['chr'] == '2L'

    def test_no_provenance(self):
        adapter = TfbsAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=DMEL_SAMPLE,
            label='tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
        )
        _, _, props = next(iter(adapter.get_nodes()))
        assert 'source' not in props
        assert 'source_url' not in props

    def test_no_properties(self):
        adapter = TfbsAdapter(
            write_properties=False,
            add_provenance=False,
            filepath=DMEL_SAMPLE,
            label='tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
        )
        _, _, props = next(iter(adapter.get_nodes()))
        assert props == {}


class TestDmelGzippedInput:
    @pytest.fixture()
    def gz_sample(self, tmp_path):
        src = Path(DMEL_SAMPLE)
        gz_path = tmp_path / 'sample_modern_dmel_tfbs.tsv.gz'
        with open(src, 'rb') as f_in:
            with gzip.open(gz_path, 'wb') as f_out:
                f_out.write(f_in.read())
        return str(gz_path)

    def test_gz_nodes(self, gz_sample):
        adapter = TfbsAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gz_sample,
            label='tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
        )
        nodes = list(adapter.get_nodes())
        assert len(nodes) == 6

    def test_gz_edges(self, gz_sample):
        adapter = TfbsAdapter(
            write_properties=True,
            add_provenance=False,
            filepath=gz_sample,
            label='gene_tfbs',
            taxon_id=7227,
            input_format='modern_tsv',
            tf_map_path=DMEL_TF_MAP,
            assembly='dm6',
            gene_prefix='FlyBase',
        )
        edges = list(adapter.get_edges())
        assert len(edges) == 6
