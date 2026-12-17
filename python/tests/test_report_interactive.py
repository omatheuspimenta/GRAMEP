import re
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'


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
