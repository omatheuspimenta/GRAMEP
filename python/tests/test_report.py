import ast
import base64
import html
import json
import random
import re
import shutil
import tomllib
from html.parser import HTMLParser
from pathlib import Path

import pytest
from typer.testing import CliRunner

from gramep.cli import app
from gramep.report import build_report

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
SYN_ANN = 'tests/data/syn_snp/annotation.gff3'
_REPORT_PKG = Path(__file__).resolve().parents[1] / 'gramep' / 'report'
_BUILD_PATH = _REPORT_PKG / 'build.py'
_CSS_PATH = _REPORT_PKG / 'static' / 'report.css'
_TEXT_PATH = _REPORT_PKG / 'templates' / 'text.toml'
_BANNED_PATH = Path(__file__).resolve().parent / 'banned_phrases.txt'


class _SummaryParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.in_table = False
        self.current_field: str | None = None
        self.chunks: list[str] = []
        self.cells: list[tuple[str, str]] = []

    def handle_starttag(
        self, tag: str, attrs: list[tuple[str, str | None]]
    ) -> None:
        attr_map = dict(attrs)
        if tag == 'table' and attr_map.get('id') == 'summary-table':
            self.in_table = True
        elif self.in_table and tag == 'td' and 'data-field' in attr_map:
            self.current_field = attr_map['data-field']
            self.chunks = []

    def handle_endtag(self, tag: str) -> None:
        if tag == 'table' and self.in_table:
            self.in_table = False
        elif tag == 'td' and self.current_field is not None:
            self.cells.append((self.current_field, ''.join(self.chunks)))
            self.current_field = None

    def handle_data(self, data: str) -> None:
        if self.current_field is not None:
            self.chunks.append(data)


class _SectionParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.section_ids: list[str] = []
        self.depth = 0
        self.in_methods = False
        self.methods_chunks: list[str] = []

    def handle_starttag(
        self, tag: str, attrs: list[tuple[str, str | None]]
    ) -> None:
        if tag == 'section':
            self.depth += 1
            sec_id = dict(attrs).get('id')
            if sec_id is not None:
                self.section_ids.append(sec_id)
                if sec_id == 'methods':
                    self.in_methods = True

    def handle_endtag(self, tag: str) -> None:
        if tag == 'section' and self.depth > 0:
            self.depth -= 1
            if self.depth == 0:
                self.in_methods = False

    def handle_data(self, data: str) -> None:
        if self.in_methods:
            self.methods_chunks.append(data)


class _TileParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.current_field: str | None = None
        self.chunks: list[str] = []
        self.tiles: list[tuple[str, str]] = []

    def handle_starttag(
        self, tag: str, attrs: list[tuple[str, str | None]]
    ) -> None:
        attr_map = dict(attrs)
        classes = (attr_map.get('class') or '').split()
        if tag == 'p' and 'tile-value' in classes and 'data-field' in attr_map:
            self.current_field = attr_map['data-field']
            self.chunks = []

    def handle_endtag(self, tag: str) -> None:
        if tag == 'p' and self.current_field is not None:
            self.tiles.append((self.current_field, ''.join(self.chunks)))
            self.current_field = None

    def handle_data(self, data: str) -> None:
        if self.current_field is not None:
            self.chunks.append(data)


def _run_syn_snp(out_dir: Path, apath: str | None = None) -> Path:
    cmd = [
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
        '--no-interactive',
    ]
    if apath is not None:
        cmd.extend(['--apath', apath])
    res = runner.invoke(app, cmd)
    assert res.exit_code == 0, res.output
    return out_dir / 'variant'


@pytest.fixture(scope='module')
def class_dir(tmp_path_factory) -> Path:
    out_dir = tmp_path_factory.mktemp('report_syn_snp')
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv('SOURCE_DATE_EPOCH', '1700000000')
        return _run_syn_snp(out_dir)


@pytest.fixture(scope='module')
def report_html(class_dir: Path) -> str:
    return (class_dir / 'report.html').read_text(encoding='utf-8')


def test_single_file(report_html: str) -> None:
    attr_re = re.compile(
        r"""(?:src|href|xlink:href)\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s>]+))""",
        flags=re.IGNORECASE,
    )
    for dq, sq, uq in attr_re.findall(report_html):
        val = dq or sq or uq
        assert val.startswith(('#', 'data:')), val
    lower = report_html.lower()
    assert '<script' not in lower
    assert '<link' not in lower
    assert '@import' not in lower
    style_match = re.search(
        r'<style>(.*?)</style>', report_html, flags=re.DOTALL
    )
    assert style_match is not None
    assert 'url(' not in style_match.group(1).lower()
    url_re = re.compile(r"""url\(\s*['"]?([^'")\s]+)""", flags=re.IGNORECASE)
    for target in url_re.findall(report_html):
        assert target.startswith('#'), target


def test_deterministic(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv('SOURCE_DATE_EPOCH', '1700000000')
    dir_a = _run_syn_snp(tmp_path / 'a')
    dir_b = _run_syn_snp(tmp_path / 'b')
    bytes_a = (dir_a / 'report.html').read_bytes()
    bytes_b = (dir_b / 'report.html').read_bytes()
    assert bytes_a == bytes_b


def test_numbers_trace_to_run_json(class_dir: Path, report_html: str) -> None:
    parser = _SummaryParser()
    parser.feed(report_html)
    assert len(parser.cells) >= 8
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    for field, cell_text in parser.cells:
        cur = run
        for part in field.split('.'):
            cur = cur[part]
        assert cell_text == str(cur), (field, cell_text, cur)


def test_no_emoji_or_icons(report_html: str) -> None:
    for ch in report_html:
        code = ord(ch)
        assert not (0x1F000 <= code <= 0x1FAFF)
        assert not (0x2600 <= code <= 0x27BF)
    lower = report_html.lower()
    for forbidden in ('font-awesome', 'material-icons', '@font-face'):
        assert forbidden not in lower


def test_no_banned_phrases(report_html: str) -> None:
    phrases = [
        line.strip().lower()
        for line in _BANNED_PATH.read_text(encoding='utf-8').splitlines()
        if line.strip()
    ]
    lower = report_html.lower()
    for phrase in phrases:
        assert phrase not in lower, phrase


def test_text_is_static(report_html: str) -> None:
    tree = ast.parse(_BUILD_PATH.read_text(encoding='utf-8'))
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Constant)
            and isinstance(node.value, str)
            and len(node.value) > 40
        ):
            assert node.value not in report_html


def test_sections_present_and_ordered(report_html: str) -> None:
    parser = _SectionParser()
    parser.feed(report_html)
    assert parser.section_ids == [
        'summary',
        'kmers',
        'mutations',
        'distribution',
        'hotspots',
        'sufficiency',
        'methods',
        'parameters',
    ]


def test_low_confidence_banner(
    class_dir: Path, tmp_path: Path, report_html: str
) -> None:
    assert 'id="low-confidence"' in report_html
    copy_dir = tmp_path / 'no_warn'
    shutil.copytree(class_dir, copy_dir)
    run_path = copy_dir / 'run.json'
    run = json.loads(run_path.read_text(encoding='utf-8'))
    run['warnings'] = []
    run_path.write_text(json.dumps(run), encoding='utf-8')
    out_path = build_report(copy_dir)
    rebuilt = out_path.read_text(encoding='utf-8')
    assert 'id="low-confidence"' not in rebuilt


def test_style_constraints() -> None:
    css = _CSS_PATH.read_text(encoding='utf-8')
    lower = css.lower()
    assert 'gradient' not in lower
    assert 'box-shadow' not in lower
    for val in re.findall(r'border-radius\s*:\s*([^;]+);', lower):
        for token in val.split():
            if token == '0':
                continue
            assert token.endswith('px'), token
            assert float(token[:-2]) <= 4.0, token
    non_grey: set[str] = set()
    for hex_val in re.findall(r'#([0-9a-fA-F]{3}|[0-9a-fA-F]{6})\b', css):
        norm = hex_val.lower()
        if len(norm) == 3:
            r, g, b = norm[0], norm[1], norm[2]
        else:
            r, g, b = norm[0:2], norm[2:4], norm[4:6]
        if not (r == g == b):
            non_grey.add(f'#{norm}')
    assert len(non_grey) <= 1, non_grey


def test_methods_paragraph_parameters(report_html: str) -> None:
    parser = _SectionParser()
    parser.feed(report_html)
    methods_text = ''.join(parser.methods_chunks)
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    assert '15' in methods_text
    assert text['strand']['stranded'] in methods_text
    assert text['frequency']['prevalence'] in methods_text
    assert '18' in methods_text
    assert '10.1186/s12859-025-06037-z' in methods_text


def test_missing_optional_inputs_and_classification(
    class_dir: Path, tmp_path: Path
) -> None:
    copy_dir = tmp_path / 'minimal'
    shutil.copytree(class_dir, copy_dir)
    (copy_dir / 'hotspots.tsv').unlink()
    (copy_dir / 'stability.tsv').unlink()
    shutil.rmtree(copy_dir / 'plots')
    (copy_dir / 'classification.json').write_text(
        json.dumps({'predicted': 'variant', 'score': 0.99}), encoding='utf-8'
    )
    out = copy_dir / 'custom_report.html'
    returned = build_report(copy_dir, out=out)
    assert returned == out
    html = out.read_text(encoding='utf-8')
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    assert text['hotspots']['unavailable'] in html
    assert text['sufficiency']['unavailable'] in html
    assert text['kmers']['plot_unavailable'] in html
    assert text['distribution']['density_unavailable'] in html
    parser = _SectionParser()
    parser.feed(html)
    assert 'classification' in parser.section_ids


def test_unique_ids(report_html: str) -> None:
    ids = re.findall(r'\bid="([^"]+)"', report_html)
    assert len(ids) == len(set(ids))
    id_set = set(ids)
    href_targets = re.findall(
        r'(?:xlink:)?href="#([^"]+)"', report_html, flags=re.IGNORECASE
    )
    url_targets = re.findall(
        r'url\(#([^)]+)\)', report_html, flags=re.IGNORECASE
    )
    for target in (*href_targets, *url_targets):
        assert target in id_set, target


def test_logo_embedded(report_html: str) -> None:
    matches = re.findall(r'<img class="logo"[^>]*\bsrc="([^"]+)"', report_html)
    assert len(matches) == 1
    src = matches[0]
    prefix = 'data:image/png;base64,'
    assert src.startswith(prefix)
    decoded = base64.b64decode(src[len(prefix) :])
    assert decoded.startswith(b'\x89PNG')
    assert decoded == (_REPORT_PKG / 'static' / 'logo.png').read_bytes()


def test_leads_present(report_html: str) -> None:
    text = tomllib.loads(_TEXT_PATH.read_text(encoding='utf-8'))
    sections = (
        'kmers',
        'mutations',
        'distribution',
        'hotspots',
        'sufficiency',
        'parameters',
    )
    for sec in sections:
        lead = html.escape(text[sec]['lead'], quote=False)
        assert lead in report_html, sec


def test_footer(class_dir: Path, report_html: str) -> None:
    match = re.search(
        r'<footer class="page-footer">(.*?)</footer>',
        report_html,
        flags=re.DOTALL,
    )
    assert match is not None
    footer_html = match.group(1)
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    assert run['version'] in footer_html
    assert '10.1186/s12859-025-06037-z' in footer_html


def test_title_has_class(report_html: str) -> None:
    assert '<title>GRAMEP report: variant</title>' in report_html


def test_date_format(report_html: str) -> None:
    match = re.search(
        r'<header class="masthead">(.*?)</header>',
        report_html,
        flags=re.DOTALL,
    )
    assert match is not None
    assert '2023-11-14 22:13 UTC' in match.group(1)


def test_tiles_trace_to_run_json(class_dir: Path, report_html: str) -> None:
    parser = _TileParser()
    parser.feed(report_html)
    assert len(parser.tiles) >= 4
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    for field, value_text in parser.tiles:
        cur = run
        for part in field.split('.'):
            cur = cur[part]
        assert value_text == str(cur), (field, value_text, cur)
    assert 'k\u2011mer length' in report_html
    assert 'Exclusive k\u2011mers' in report_html


def test_summary_sentence(class_dir: Path, report_html: str) -> None:
    match = re.search(
        r'<p class="summary-sentence">(.*?)</p>',
        report_html,
        flags=re.DOTALL,
    )
    assert match is not None
    sentence = match.group(1)
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    assert str(run['counts']['n_samples']) in sentence
    assert str(run['counts']['n_events']) in sentence
    assert 'change a protein' not in sentence


def test_mutation_table_annotated(tmp_path: Path) -> None:
    ann_dir = _run_syn_snp(tmp_path / 'annotated', apath=SYN_ANN)
    report = (ann_dir / 'report.html').read_text(encoding='utf-8')
    sec = re.search(
        r'<section id="mutations">(.*?)</section>', report, flags=re.DOTALL
    )
    assert sec is not None
    mut_html = sec.group(1)
    assert re.search(
        r'<div class="table-wrap">\s*<table>.*?</table>\s*</div>',
        mut_html,
        flags=re.DOTALL,
    )
    headers = [
        h.strip()
        for h in re.findall(
            r'<th(?:\s[^>]*)?>(.*?)</th>', mut_html, flags=re.DOTALL
        )
    ]
    assert headers == [
        'Protein change',
        'Nucleotide change',
        'Gene',
        'Product',
        'Type',
        'Position',
        'Samples carrying',
    ]
    assert 'Mutation' not in headers
    rows = re.findall(r'<tr>(.*?)</tr>', mut_html, flags=re.DOTALL)
    row_3100 = next(r for r in rows if '>3,100<' in r)
    assert 'cdsB:S4*' in row_3100
    assert '18 / 20 (90.0%)' in row_3100
    assert 'width: 90.0%' in row_3100
    row_3050 = next(r for r in rows if '>3,050<' in r)
    assert '20 / 20 (100%)' in row_3050


def test_mutation_table_unannotated(report_html: str) -> None:
    sec = re.search(
        r'<section id="mutations">(.*?)</section>',
        report_html,
        flags=re.DOTALL,
    )
    assert sec is not None
    mut_html = sec.group(1)
    assert re.search(
        r'<div class="table-wrap">\s*<table>.*?</table>\s*</div>',
        mut_html,
        flags=re.DOTALL,
    )
    headers = [
        h.strip()
        for h in re.findall(
            r'<th(?:\s[^>]*)?>(.*?)</th>', mut_html, flags=re.DOTALL
        )
    ]
    assert headers == [
        'Nucleotide change',
        'Type',
        'Position',
        'Samples carrying',
    ]


def test_hotspot_location_format(class_dir: Path, tmp_path: Path) -> None:
    copy_dir = tmp_path / 'hotspot_fmt'
    shutil.copytree(class_dir, copy_dir)
    header = (
        'contig\tstart0\tend0\tn_sites\tfold\tq_poisson\tq_nb\tconfidence\n'
    )
    row = 'syn_ref\t2999\t3299\t4\t12.500\t1.0e-3\t\thigh_confidence\n'
    (copy_dir / 'hotspots.tsv').write_text(header + row, encoding='utf-8')
    rebuilt = build_report(copy_dir).read_text(encoding='utf-8')
    sec = re.search(
        r'<section id="hotspots">(.*?)</section>', rebuilt, flags=re.DOTALL
    )
    assert sec is not None
    hs_html = sec.group(1)
    assert 'syn_ref:3,000-3,299' in hs_html
    assert '>300<' in hs_html
    assert '12.5\u00d7' in hs_html
    assert '>\u2013<' in hs_html
    assert '>High<' in hs_html


def test_hotspot_skips_empty_gene_name(
    class_dir: Path, tmp_path: Path
) -> None:
    copy_dir = tmp_path / 'hotspot_empty_gene'
    shutil.copytree(class_dir, copy_dir)
    hs_header = (
        'contig\tstart0\tend0\tn_sites\tfold\tq_poisson\tq_nb\tconfidence\n'
    )
    hs_row = 'syn_ref\t2999\t3299\t4\t12.500\t1.0e-3\t\thigh_confidence\n'
    (copy_dir / 'hotspots.tsv').write_text(
        hs_header + hs_row, encoding='utf-8'
    )
    genes_tsv = copy_dir / 'plots' / 'lollipop_genes.tsv'
    genes_header = 'contig\tstart\tend\tname\trow\thas_mutation\n'
    genes_rows = (
        'syn_ref\t3000\t3050\tgeneA\t0\t1\n'
        'syn_ref\t3060\t3090\t\t0\t0\n'
        'syn_ref\t3100\t3150\tgeneB\t0\t1\n'
    )
    genes_tsv.write_text(genes_header + genes_rows, encoding='utf-8')
    rebuilt = build_report(copy_dir).read_text(encoding='utf-8')
    sec = re.search(
        r'<section id="hotspots">(.*?)</section>', rebuilt, flags=re.DOTALL
    )
    assert sec is not None
    hs_html = sec.group(1)
    assert 'geneA, geneB' in hs_html
    assert ', ,' not in hs_html
    assert not re.search(r'<td(?:\s[^>]*)?>\s*, ', hs_html)


def test_sufficiency_figure_and_verdict(report_html: str) -> None:
    sec = re.search(
        r'<section id="sufficiency">(.*?)</section>',
        report_html,
        flags=re.DOTALL,
    )
    assert sec is not None
    suf_html = sec.group(1)
    assert '<svg' in suf_html
    reached_re = r'The mean similarity reaches 0\.95 with \d+ samples\.'
    not_reached_re = (
        r'The mean similarity stays below 0\.95 even with \d+ samples,'
    )
    assert re.search(reached_re, suf_html) or re.search(
        not_reached_re, suf_html
    )


def test_details_folding(report_html: str) -> None:
    summary_sec = re.search(
        r'<section id="summary">(.*?)</section>', report_html, flags=re.DOTALL
    )
    assert summary_sec is not None
    assert re.search(
        r'<details>.*?<table id="summary-table">.*?</details>',
        summary_sec.group(1),
        flags=re.DOTALL,
    )
    params_sec = re.search(
        r'<section id="parameters">(.*?)</section>',
        report_html,
        flags=re.DOTALL,
    )
    assert params_sec is not None
    assert re.search(
        r'<details>.*?<table>.*?</details>',
        params_sec.group(1),
        flags=re.DOTALL,
    )


def test_rescued_kmers_reported(tmp_path: Path) -> None:
    rng = random.Random(7)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    alt = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
    carrier = ref[:1499] + alt[ref[1499]] + ref[1500:]
    masked = carrier[:1492] + 'N' + carrier[1493:1506] + 'N' + carrier[1507:]
    ref_path = tmp_path / 'ref.fasta'
    ref_path.write_text(f'>r\n{ref}\n', encoding='utf-8')
    records = [f'>m{i}\n{masked}\n' for i in range(7)]
    records += [f'>c{i}\n{carrier}\n' for i in range(3)]
    cls_path = tmp_path / 'cls.fasta'
    cls_path.write_text(''.join(records), encoding='utf-8')
    out_dir = tmp_path / 'out'
    cmd = [
        'get-mutations',
        '--rpath',
        str(ref_path),
        '--spath',
        str(cls_path),
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(out_dir),
        '--no-interactive',
    ]
    res = runner.invoke(app, cmd)
    assert res.exit_code == 0, res.output
    report = (out_dir / 'cls' / 'report.html').read_text(encoding='utf-8')
    parser = _SummaryParser()
    parser.feed(report)
    assert ('counts.n_rescued', '15') in parser.cells
    assert 'Another 15 k-mers below the threshold were kept' in report
    assert 'at most 7 samples had an ambiguous base' in report


def test_no_rescued_sentence_without_rescue(report_html: str) -> None:
    assert 'k-mers below the threshold were kept' not in report_html
