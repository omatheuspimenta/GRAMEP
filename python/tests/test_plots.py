import csv
import re
from pathlib import Path

from matplotlib.colors import to_hex
from matplotlib.figure import Figure

from gramep.plots import (
    OKABE_ITO,
    _TsvRows,
    density_map,
    lollipop,
    rainfall,
    sample_heatmap,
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

ANNOTATION = [('geneA', 5, 30), ('geneB', 40, 80)]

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


def _all_figures(tmp_path: Path) -> list[tuple[str, Figure, Path]]:
    return [
        (
            'lollipop',
            lollipop(MUTATIONS, ANNOTATION, tmp_path / 'lollipop'),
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
    ]


def test_labels_with_units(tmp_path):
    unit_re = re.compile(r'\(.+\)$')
    for _, fig, _ in _all_figures(tmp_path):
        for ax in fig.axes:
            xl = ax.get_xlabel()
            yl = ax.get_ylabel()
            if ax.get_label() == '<colorbar>':
                label = xl or yl
                if label:
                    assert unit_re.search(label)
            elif xl or yl:
                assert xl and yl
                assert unit_re.search(xl)
                assert unit_re.search(yl)


def test_files_written(tmp_path):
    expected_headers = {
        'lollipop': 'contig\tpos\tref\talt\ttype\tfraction',
        'density': 'contig\tstart0\tend0\tdensity_per_kb',
        'rainfall': 'contig\tpos\ttype\tdistance',
        'threshold': 'count_value\tentropy_sum\tselected',
        'heatmap': 'sample\twindow\tcount',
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
    assert fig_d.axes[0].collections[0].get_cmap().name == 'viridis'

    fig_h = sample_heatmap(PER_SAMPLE, 50, tmp_path / 'heatmap')
    assert fig_h.axes[0].images[0].get_cmap().name == 'viridis'


def test_titles_short(tmp_path):
    for _, fig, _ in _all_figures(tmp_path):
        title = fig.axes[0].get_title()
        assert title and len(title.split()) <= 6


def test_svg_deterministic(tmp_path):
    lollipop(MUTATIONS, ANNOTATION, tmp_path / 'a')
    lollipop(MUTATIONS, ANNOTATION, tmp_path / 'b')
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

    ann = [('orf1', 10, 30), ('orf1', 40, 60)]
    fig_l = lollipop(MUTATIONS, ann, tmp_path / 'lollipop_uniq')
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
