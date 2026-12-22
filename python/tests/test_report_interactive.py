import csv
import json
import re
import tomllib
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app
from gramep.plots import _read_contig_lengths
from gramep.report import build_report

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
SYN_ANN = 'tests/data/syn_snp/annotation.gff3'
_TEXT_PATH = (
    Path(__file__).resolve().parents[1]
    / 'gramep'
    / 'report'
    / 'templates'
    / 'text.toml'
)


def _extract_plotly_figure(html: str, div_id: str) -> tuple[str, list, dict]:
    match = re.search(
        rf'Plotly\.newPlot\(\s*"{re.escape(div_id)}"\s*,\s*', html
    )
    assert match is not None, div_id
    decoder = json.JSONDecoder()
    data, pos = decoder.raw_decode(html, match.end())
    while pos < len(html) and html[pos] in ' \t\r\n,':
        pos += 1
    layout, end = decoder.raw_decode(html, pos)
    return html[match.end() : end], data, layout


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open('r', encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def _run_syn_snp(out_dir: Path, *extra_args: str) -> Path:
    res = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            SYN_REF,
            '--spath',
            SYN_VAR,
            '-w',
            '15',
            '-s',
            '1',
            '--save-path',
            str(out_dir),
            *extra_args,
        ],
    )
    assert res.exit_code == 0, res.output
    return out_dir / 'variant'


def test_interactive_embeds_plotly(tmp_path: Path) -> None:
    report_path = _run_syn_snp(tmp_path) / 'report.html'
    html = report_path.read_text(encoding='utf-8')
    assert 'id="plot-lollipop"' in html
    assert 'id="plot-density"' in html
    assert html.count('Plotly.newPlot') >= 2
    assert html.count('plotly.js v') == 1
    assert html.count('<script') >= 1
    assert re.search(r'<script\b[^>]*\bsrc\s*=', html, re.IGNORECASE) is None
    lower = html.lower()
    assert '<link' not in lower
    assert report_path.stat().st_size < 10 * 1024 * 1024


def test_no_interactive_flag(tmp_path: Path) -> None:
    report_path = _run_syn_snp(tmp_path, '--no-interactive') / 'report.html'
    html = report_path.read_text(encoding='utf-8')
    assert '<script' not in html.lower()
    assert 'id="density-figure_1"' in html


def test_without_plotly(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr('gramep.report.build.plotly_available', lambda: False)
    report_path = _run_syn_snp(tmp_path) / 'report.html'
    html = report_path.read_text(encoding='utf-8')
    assert '<script' not in html.lower()


def test_interactive_deterministic(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv('SOURCE_DATE_EPOCH', '1700000000')
    dir_a = _run_syn_snp(tmp_path / 'a')
    dir_b = _run_syn_snp(tmp_path / 'b')
    bytes_a = (dir_a / 'report.html').read_bytes()
    bytes_b = (dir_b / 'report.html').read_bytes()
    assert bytes_a == bytes_b


def test_interactive_lollipop_labels_and_genes(tmp_path: Path) -> None:
    class_dir = _run_syn_snp(tmp_path, '--apath', SYN_ANN)
    html = (class_dir / 'report.html').read_text(encoding='utf-8')
    raw_fig, data, layout = _extract_plotly_figure(html, 'plot-lollipop')
    assert '"textangle":-90' in raw_fig
    labels = [r['label'] for r in _read_tsv(class_dir / 'plots/lollipop.tsv')]
    assert labels
    for label in labels:
        assert label in raw_fig
    assert 'geneA' in raw_fig
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    assert any(
        trace.get('hovertemplate') == text['interactive']['mutation_hover']
        for trace in data
    )
    assert any(
        trace.get('hovertemplate') == text['interactive']['gene_hover']
        for trace in data
    )
    assert all(shape.get('opacity') == 1 for shape in layout.get('shapes', []))


def test_interactive_without_annotation(tmp_path: Path) -> None:
    class_dir = _run_syn_snp(tmp_path)
    html = (class_dir / 'report.html').read_text(encoding='utf-8')
    raw_fig, data, _ = _extract_plotly_figure(html, 'plot-lollipop')
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    assert all(
        trace.get('hovertemplate') != text['interactive']['gene_hover']
        for trace in data
    )
    labels = [r['label'] for r in _read_tsv(class_dir / 'plots/lollipop.tsv')]
    assert labels
    for label in labels:
        assert label in raw_fig


def test_interactive_density_skips_zero(tmp_path: Path) -> None:
    class_dir = _run_syn_snp(tmp_path)
    html = (class_dir / 'report.html').read_text(encoding='utf-8')
    density_rows = _read_tsv(class_dir / 'plots/density.tsv')
    nonzero_count = sum(
        1 for r in density_rows if float(r['density_per_kb']) > 0.0
    )
    _, data, layout = _extract_plotly_figure(html, 'plot-density')
    entries = [
        entry for trace in data for entry in trace.get('customdata', [])
    ]
    assert len(entries) == nonzero_count
    assert all(entry[3] != 0.0 for entry in entries)
    assert all(shape.get('opacity') == 1 for shape in layout.get('shapes', []))
    assert layout['height'] >= 260
    max_len = max(_read_contig_lengths(class_dir / 'mutations.vcf').values())
    assert layout['xaxis']['range'] == [0, max_len]


def test_interactive_lollipop_empty_gene_name(tmp_path: Path) -> None:
    class_dir = _run_syn_snp(tmp_path, '--apath', SYN_ANN)
    genes_tsv = class_dir / 'plots' / 'lollipop_genes.tsv'
    genes_header = 'contig\tstart\tend\tname\trow\thas_mutation\n'
    genes_rows = (
        'syn_ref\t3000\t4000\t\t0\t0\nsyn_ref\t4100\t4500\tgeneA\t0\t1\n'
    )
    genes_tsv.write_text(genes_header + genes_rows, encoding='utf-8')
    html = build_report(class_dir).read_text(encoding='utf-8')
    _, data, _ = _extract_plotly_figure(html, 'plot-lollipop')
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    gene_hover = next(
        t
        for t in data
        if t.get('hovertemplate') == text['interactive']['gene_hover']
    )
    assert gene_hover['customdata'][0][0] == '\u2013'
    text_traces = [t for t in data if t.get('mode') == 'text']
    assert all('' not in t.get('text', []) for t in text_traces)
