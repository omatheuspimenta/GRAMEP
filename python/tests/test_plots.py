import csv
import logging
import random
import re
from pathlib import Path

import pytest
from matplotlib.collections import PathCollection
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

from gramep.plots import (
    OKABE_ITO,
    SEQUENTIAL_CMAP,
    _TsvRows,
    density_map,
    genome_offsets,
    lollipop,
    mutation_label,
    nt_label,
    pack_rows,
    rainfall,
    read_gene_track,
    sample_heatmap,
    spread_labels,
    stability_plot,
    threshold_plot,
)

MUTATIONS = [
    {
        'contig': 'c1',
        'pos': '10',
        'ref': 'A',
        'alt': 'G',
        'type': 'SNP',
        'fraction': '0.8',
    },
    {
        'contig': 'c1',
        'pos': '50',
        'ref': 'C',
        'alt': 'CA',
        'type': 'INS',
        'fraction': '0.5',
    },
    {
        'contig': 'c2',
        'pos': '20',
        'ref': 'TT',
        'alt': 'T',
        'type': 'DEL',
        'fraction': '0.9',
    },
    {
        'contig': 'c2',
        'pos': '120',
        'ref': 'G',
        'alt': 'A',
        'type': 'SNP',
        'fraction': '0.4',
    },
]

ANNOTATION = [
    {'contig': 'c1', 'start': 5, 'end': 30, 'name': 'geneA'},
    {'contig': 'c1', 'start': 40, 'end': 80, 'name': 'geneB'},
]

DENSITY = [
    {
        'contig': 'c1',
        'start0': '0',
        'end0': '100',
        'density_per_kb': '20.0',
    },
    {
        'contig': 'c2',
        'start0': '0',
        'end0': '100',
        'density_per_kb': '10.0',
    },
    {
        'contig': 'c3',
        'start0': '0',
        'end0': '100',
        'density_per_kb': '0.0',
    },
]

HOTSPOTS = [
    {
        'contig': 'c1',
        'start0': '0',
        'end0': '100',
        'confidence': 'high_confidence',
    },
    {
        'contig': 'c2',
        'start0': '0',
        'end0': '100',
        'confidence': 'possible',
    },
]

CONTIG_LENGTHS = {'c1': 200, 'c2': 200, 'c3': 150}

CURVE = [
    {'count_value': '1', 'entropy_sum': '0.2', 'selected': '0'},
    {'count_value': '2', 'entropy_sum': '0.7', 'selected': '1'},
    {'count_value': '3', 'entropy_sum': '1.0', 'selected': '0'},
]

PER_SAMPLE = [
    {
        'sample': 's2',
        'contig': 'c1',
        'pos': '10',
        'ref': 'A',
        'alt': 'G',
        'type': 'SNP',
    },
    {
        'sample': 's1',
        'contig': 'c1',
        'pos': '60',
        'ref': 'C',
        'alt': 'T',
        'type': 'SNP',
    },
    {
        'sample': 's1',
        'contig': 'c2',
        'pos': '25',
        'ref': 'G',
        'alt': 'A',
        'type': 'SNP',
    },
]

STABILITY = [
    {'n_samples': '2', 'jaccard_to_full': '0.8'},
    {'n_samples': '2', 'jaccard_to_full': '0.9'},
    {'n_samples': '4', 'jaccard_to_full': '1.0'},
    {'n_samples': '4', 'jaccard_to_full': '1.0'},
]


def _all_figures(tmp_path: Path) -> list[tuple[str, Figure, Path]]:
    return [
        (
            'lollipop',
            lollipop(
                MUTATIONS, ANNOTATION, tmp_path / 'lollipop', CONTIG_LENGTHS
            ),
            tmp_path / 'lollipop',
        ),
        (
            'density',
            density_map(
                DENSITY, HOTSPOTS, CONTIG_LENGTHS, tmp_path / 'density'
            ),
            tmp_path / 'density',
        ),
        (
            'rainfall',
            rainfall(MUTATIONS, tmp_path / 'rainfall'),
            tmp_path / 'rainfall',
        ),
        (
            'threshold',
            threshold_plot(CURVE, tmp_path / 'threshold'),
            tmp_path / 'threshold',
        ),
        (
            'heatmap',
            sample_heatmap(PER_SAMPLE, 50, tmp_path / 'heatmap'),
            tmp_path / 'heatmap',
        ),
        (
            'stability',
            stability_plot(STABILITY, tmp_path / 'stability'),
            tmp_path / 'stability',
        ),
    ]


def test_labels_with_units(tmp_path):
    unit_re = re.compile(r'\(.+\)$')
    for _, fig, _ in _all_figures(tmp_path):
        has_xl = False
        has_yl = False
        for ax in fig.axes:
            xl = ax.get_xlabel()
            yl = ax.get_ylabel()
            if xl:
                has_xl = True
                assert unit_re.search(xl)
            if yl:
                has_yl = True
                assert unit_re.search(yl)
        assert has_xl and has_yl


def test_files_written(tmp_path):
    expected_headers = {
        'lollipop': (
            'contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\t'
            'label\taa_change\tgene\tproduct'
        ),
        'density': 'contig\tstart0\tend0\tdensity_per_kb',
        'rainfall': 'contig\tpos\ttype\tdistance',
        'threshold': 'count_value\tentropy_sum\tselected',
        'heatmap': 'sample\twindow\tcount',
        'stability': 'n_samples\tmean_jaccard\tmin_jaccard\tmax_jaccard',
    }
    for name, _, prefix in _all_figures(tmp_path):
        svg = prefix.with_suffix('.svg').read_text(encoding='utf-8')
        assert svg.startswith('<?xml')
        tsv_lines = (
            prefix.with_suffix('.tsv').read_text(encoding='utf-8').splitlines()
        )
        assert tsv_lines[0] == expected_headers[name]


def test_density_one_bar_per_contig(tmp_path):
    fig = density_map(DENSITY, HOTSPOTS, CONTIG_LENGTHS, tmp_path / 'density')
    contig_patches = [
        p
        for p in fig.axes[0].patches
        if (p.get_gid() or '').startswith('contig:')
    ]
    assert len(contig_patches) == 3


def test_hotspot_brackets(tmp_path):
    fig = density_map(DENSITY, HOTSPOTS, CONTIG_LENGTHS, tmp_path / 'density')
    lines = [
        ln
        for ln in fig.axes[0].lines
        if (ln.get_gid() or '').startswith('hotspot:')
    ]
    high = [
        ln
        for ln in lines
        if ln.get_gid().startswith('hotspot:high_confidence:')
    ]
    poss = [ln for ln in lines if ln.get_gid().startswith('hotspot:possible:')]
    assert len(high) == 1
    assert len(poss) == 1
    assert high[0].get_linewidth() > poss[0].get_linewidth()


def test_palette(tmp_path):
    fig_l = lollipop(MUTATIONS, None, tmp_path / 'lollipop')
    for col in fig_l.axes[0].collections:
        for rgba in col.get_facecolors():
            assert to_hex(rgba).upper() in OKABE_ITO

    fig_d = density_map(
        DENSITY, HOTSPOTS, CONTIG_LENGTHS, tmp_path / 'density'
    )
    assert fig_d.axes[0].collections[0].get_cmap().name == 'gramep_seq'

    fig_h = sample_heatmap(PER_SAMPLE, 50, tmp_path / 'heatmap')
    assert fig_h.axes[0].images[0].get_cmap().name == 'gramep_seq'
    assert to_hex(SEQUENTIAL_CMAP(0.0)).upper() == '#9ECAE1'


def test_titles_short(tmp_path):
    for _, fig, _ in _all_figures(tmp_path):
        titles = [t for ax in fig.axes if (t := ax.get_title(loc='left'))]
        assert len(titles) == 1
        assert len(titles[0].split()) <= 6


def test_svg_deterministic(tmp_path):
    lollipop(MUTATIONS, ANNOTATION, tmp_path / 'a', CONTIG_LENGTHS)
    lollipop(MUTATIONS, ANNOTATION, tmp_path / 'b', CONTIG_LENGTHS)
    assert (tmp_path / 'a.svg').read_bytes() == (
        tmp_path / 'b.svg'
    ).read_bytes()


def test_empty_inputs(tmp_path):
    calls = [
        (lollipop([], None, tmp_path / 'e_lol'), tmp_path / 'e_lol'),
        (density_map([], [], {}, tmp_path / 'e_den'), tmp_path / 'e_den'),
        (rainfall([], tmp_path / 'e_rain'), tmp_path / 'e_rain'),
        (threshold_plot([], tmp_path / 'e_thr'), tmp_path / 'e_thr'),
        (sample_heatmap([], 50, tmp_path / 'e_heat'), tmp_path / 'e_heat'),
        (stability_plot([], tmp_path / 'e_stab'), tmp_path / 'e_stab'),
    ]
    for fig, prefix in calls:
        assert isinstance(fig, Figure)
        assert prefix.with_suffix('.svg').is_file()
        assert prefix.with_suffix('.tsv').is_file()


def test_threshold_line(tmp_path):
    fig = threshold_plot(CURVE, tmp_path / 'threshold')
    lines = [ln for ln in fig.axes[0].lines if ln.get_gid() == 'threshold']
    assert len(lines) == 1
    assert list(lines[0].get_xdata()) == [2, 2]


def test_unique_gids(tmp_path):
    hotspots = [
        {
            'contig': 'c1',
            'start0': 10,
            'end0': 20,
            'confidence': 'high_confidence',
        },
        {
            'contig': 'c1',
            'start0': 30,
            'end0': 40,
            'confidence': 'possible',
        },
        {
            'contig': 'c1',
            'start0': 50,
            'end0': 60,
            'confidence': 'high_confidence',
        },
    ]
    fig_d = density_map(
        DENSITY, hotspots, CONTIG_LENGTHS, tmp_path / 'density_uniq'
    )
    gids_d = [
        a.get_gid() for a in fig_d.findobj(lambda a: a.get_gid() is not None)
    ]
    assert len(gids_d) == len(set(gids_d))

    ann = [
        {'contig': 'c1', 'start': 10, 'end': 30, 'name': 'orf1'},
        {'contig': 'c1', 'start': 40, 'end': 60, 'name': 'orf1'},
    ]
    fig_l = lollipop(
        MUTATIONS, ann, tmp_path / 'lollipop_uniq', CONTIG_LENGTHS
    )
    gids_l = [
        a.get_gid() for a in fig_l.findobj(lambda a: a.get_gid() is not None)
    ]
    assert len(gids_l) == len(set(gids_l))


def test_heatmap_from_file_equals_list(tmp_path):
    tsv_path = tmp_path / 'per_sample.tsv'
    with tsv_path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(PER_SAMPLE[0].keys()),
            delimiter='\t',
            lineterminator='\n',
        )
        writer.writeheader()
        writer.writerows(PER_SAMPLE)

    sample_heatmap(PER_SAMPLE, 50, tmp_path / 'a')
    sample_heatmap(_TsvRows(tsv_path), 50, tmp_path / 'b')

    assert (tmp_path / 'a.tsv').read_bytes() == (
        tmp_path / 'b.tsv'
    ).read_bytes()
    assert (tmp_path / 'a.svg').read_bytes() == (
        tmp_path / 'b.svg'
    ).read_bytes()


def test_tsv_rows_empty(tmp_path):
    empty_path = tmp_path / 'empty.tsv'
    empty_path.write_text('sample\tcontig\tpos\n', encoding='utf-8')
    empty_rows = _TsvRows(empty_path)
    assert bool(empty_rows) is False
    assert list(empty_rows) == []

    one_path = tmp_path / 'one.tsv'
    one_path.write_text('sample\tcontig\tpos\ns1\tc1\t10\n', encoding='utf-8')
    one_rows = _TsvRows(one_path)
    assert bool(one_rows) is True
    expected = [{'sample': 's1', 'contig': 'c1', 'pos': '10'}]
    assert list(one_rows) == expected
    assert list(one_rows) == expected


def test_stability_means(tmp_path):
    prefix = tmp_path / 'stability'
    stability_plot(STABILITY, prefix)
    lines = prefix.with_suffix('.tsv').read_text(encoding='utf-8').splitlines()
    assert lines[1:] == ['2\t0.85\t0.8\t0.9', '4\t1.0\t1.0\t1.0']


def test_density_skips_zero_windows(tmp_path):
    prefix = tmp_path / 'density'
    fig = density_map(DENSITY, HOTSPOTS, CONTIG_LENGTHS, prefix)
    assert len(fig.axes[0].collections[0].get_paths()) == 2
    lines = prefix.with_suffix('.tsv').read_text(encoding='utf-8').splitlines()
    assert len(lines) - 1 == 3


def test_heatmap_positions_in_bp(tmp_path):
    fig = sample_heatmap(PER_SAMPLE, 50, tmp_path / 'heatmap')
    ax = fig.axes[0]
    extent = ax.images[0].get_extent()
    assert (extent[0], extent[1]) == (0, 100)
    assert [t.get_text() for t in ax.get_yticklabels()] == ['s1', 's2']


def test_sample_heatmap_skips_support_none(tmp_path):
    tsv_path = tmp_path / 'per_sample.tsv'
    tsv_path.write_text(
        'sample\tcontig\tpos\tref\talt\ttype\tsupport\n'
        's1\tc\t10\tA\tC\tSNP\tkmer\n'
        's1\tc\t20\tA\tC\tSNP\tnone\n'
        's2\tc\t30\tA\tC\tSNP\talignment\n',
        encoding='utf-8',
    )
    prefix = tmp_path / 'heatmap'
    sample_heatmap(_TsvRows(tsv_path), 50, prefix)
    lines = prefix.with_suffix('.tsv').read_text(encoding='utf-8').splitlines()
    assert lines[1:] == ['s1\t0\t1', 's2\t0\t1']


def test_threshold_label(tmp_path):
    fig = threshold_plot(CURVE, tmp_path / 'threshold')
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert 'threshold = 2' in texts


def test_svg_text_is_text(tmp_path):
    prefix = tmp_path / 'threshold'
    threshold_plot(CURVE, prefix)
    svg = prefix.with_suffix('.svg').read_text(encoding='utf-8')
    assert '<text' in svg


def test_no_findfont_warning(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger='matplotlib.font_manager'):
        threshold_plot(CURVE, tmp_path / 'threshold')
    assert not any('findfont' in r.message for r in caplog.records)


def test_nt_label():
    assert nt_label(241, 'C', 'T') == 'C241T'
    assert nt_label(11287, 'GTCTGGTTTT', 'G') == 'del11288-11296'
    assert nt_label(28270, 'TA', 'T') == 'del28271'
    assert nt_label(15, 'T', 'TGGC') == 'ins15:GGC'
    assert nt_label(100, 'A', 'ACGTACGTA') == 'ins100:+8'
    assert nt_label(10, 'AC', 'GT') == 'AC10GT'


def test_mutation_label():
    base = {'pos': '241', 'ref': 'C', 'alt': 'T'}
    assert mutation_label({**base, 'aa_change': 'S:N501Y'}) == 'S:N501Y'
    multi = 'ORF1ab:T1001I;ORF1a:T1001I'
    assert mutation_label({**base, 'aa_change': multi}) == 'ORF1ab:T1001I'
    assert mutation_label({**base, 'aa_change': ''}) == 'C241T'
    assert mutation_label(base) == 'C241T'


def test_spread_labels():
    assert spread_labels([0, 0, 0], 0, 10, 1) == pytest.approx([0, 1, 2])
    assert spread_labels([5, 5, 5], 0, 10, 1) == pytest.approx([4, 5, 6])
    assert spread_labels([1, 8], 0, 10, 1) == pytest.approx([1, 8])
    assert spread_labels([10, 10], 0, 10, 1) == pytest.approx([9, 10])
    assert spread_labels([0, 0.5, 5], 0, 10, 1) == pytest.approx([0, 1, 5])
    assert spread_labels([], 0, 10, 1) == []

    expected = [i * (10 / 19) for i in range(20)]
    assert spread_labels([5] * 20, 0, 10, 1) == pytest.approx(expected)

    rng = random.Random(0)
    for _ in range(200):
        n = rng.randint(1, 30)
        lo = 0.0
        hi = rng.uniform(1.0, 100.0)
        gap = rng.uniform(0.01, 5.0)
        eff_gap = (
            (hi - lo) / (n - 1) if n > 1 and gap * (n - 1) > hi - lo else gap
        )
        xs = sorted(rng.uniform(lo, hi) for _ in range(n))
        res = spread_labels(xs, lo, hi, gap)
        assert len(res) == n
        assert all(lo - 1e-9 <= v <= hi + 1e-9 for v in res)
        for a, b in zip(res, res[1:]):
            assert b - a >= eff_gap - 1e-9


def test_pack_rows():
    assert pack_rows([(1, 10), (5, 20), (15, 30), (25, 40)]) == [0, 1, 0, 1]
    assert pack_rows([(1, 10), (2, 10), (3, 10)], max_rows=2) == [0, 1, 1]
    assert pack_rows([(25, 40), (1, 10)]) == [0, 0]


def test_read_gene_track(tmp_path):
    root = Path(__file__).resolve().parents[2]
    gff = (
        root
        / 'data'
        / 'reference_annotation'
        / 'GCF_009858895.2_ASM985889v3_genomic.gff'
    )
    genes = read_gene_track(gff, ['NC_045512.2'])
    assert len(genes) == 11
    assert [g['name'] for g in genes] == [
        'ORF1ab',
        'S',
        'ORF3a',
        'E',
        'M',
        'ORF6',
        'ORF7a',
        'ORF7b',
        'ORF8',
        'N',
        'ORF10',
    ]
    assert genes[0]['start'] == 266
    assert genes[0]['end'] == 21555
    assert read_gene_track(gff, ['other']) == []

    cds_only = tmp_path / 'cds_only.gff'
    cds_only.write_text(
        '##gff-version 3\n'
        'c1\tsrc\tCDS\t10\t20\t.\t+\t0\tID=cds1;gene=foo\n'
        'c1\tsrc\tCDS\t30\t50\t.\t+\t0\tID=cds1;gene=foo\n'
        '##FASTA\n'
        '>c1\nACGT\n',
        encoding='utf-8',
    )
    assert read_gene_track(cds_only, ['c1']) == [
        {'contig': 'c1', 'start': 10, 'end': 50, 'name': 'foo'}
    ]

    id_only = tmp_path / 'id_only.gff'
    id_only.write_text(
        'c1\tsrc\tgene\t10\t80\t.\t+\t.\tID=gene-1\n', encoding='utf-8'
    )
    unnamed = read_gene_track(id_only, ['c1'])
    assert unnamed == [{'contig': 'c1', 'start': 10, 'end': 80, 'name': ''}]
    fig = lollipop(MUTATIONS, unnamed, tmp_path / 'unnamed', CONTIG_LENGTHS)
    gene_ax = fig.axes[-1]
    assert [t for t in gene_ax.texts if t.get_text() == ''] == []


def test_genome_offsets():
    assert genome_offsets(['c1', 'c2'], {'c1': 200, 'c2': 150}) == {
        'c1': 0,
        'c2': 200,
    }


def test_lollipop_structure(tmp_path):
    fig = lollipop(
        MUTATIONS, ANNOTATION, tmp_path / 'lollipop', CONTIG_LENGTHS
    )
    assert fig.axes[0].get_ylabel() == 'Samples carrying (%)'
    labels = fig.findobj(lambda a: (a.get_gid() or '').startswith('label:'))
    connectors = fig.findobj(
        lambda a: (a.get_gid() or '').startswith('connector:')
    )
    genes = fig.findobj(lambda a: (a.get_gid() or '').startswith('gene:'))
    assert len(labels) == 4
    assert len(connectors) == 4
    assert len(genes) == 2
    assert len([ax for ax in fig.axes if ax.get_title(loc='left')]) == 1
    xs = [
        float(pt[0])
        for col in fig.axes[0].collections
        if isinstance(col, PathCollection)
        for pt in col.get_offsets()
    ]
    assert 220.0 in xs


def test_lollipop_no_labels_above_limit(tmp_path):
    many = [
        {
            'contig': 'c1',
            'pos': str(i),
            'ref': 'A',
            'alt': 'C',
            'type': 'SNP',
            'fraction': '0.5',
        }
        for i in range(1, 62)
    ]
    prefix = tmp_path / 'many'
    fig = lollipop(many, None, prefix)
    labels = fig.findobj(lambda a: (a.get_gid() or '').startswith('label:'))
    assert labels == []
    with prefix.with_suffix('.tsv').open(
        'r', encoding='utf-8', newline=''
    ) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == 61
    assert all(r['label'] for r in rows)


def test_lollipop_tsv(tmp_path):
    prefix = tmp_path / 'lollipop'
    lollipop(MUTATIONS, ANNOTATION, prefix, CONTIG_LENGTHS)
    with prefix.with_suffix('.tsv').open(
        'r', encoding='utf-8', newline=''
    ) as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        rows = list(reader)
    assert header == [
        'contig',
        'pos',
        'ref',
        'alt',
        'type',
        'n_samples',
        'n_total',
        'fraction',
        'label',
        'aa_change',
        'gene',
        'product',
    ]
    assert len(rows) == 4

    genes_tsv = prefix.parent / f'{prefix.name}_genes.tsv'
    with genes_tsv.open('r', encoding='utf-8', newline='') as f:
        gene_reader = csv.DictReader(f, delimiter='\t')
        assert gene_reader.fieldnames == [
            'contig',
            'start',
            'end',
            'name',
            'row',
            'has_mutation',
        ]
        gene_rows = list(gene_reader)
    assert [(r['name'], r['has_mutation']) for r in gene_rows] == [
        ('geneA', '1'),
        ('geneB', '1'),
    ]
