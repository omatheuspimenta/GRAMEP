import json
from pathlib import Path

import jsonschema
from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
SARS_REF = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
ALPHA = 'data/VOCs/Alpha.fasta'
SCHEMA = Path('tests/data/run.schema.json')


def _run(ref: str, spath: str, outdir: Path, *extra: str) -> tuple[int, Path]:
    args = [
        'get-mutations',
        '--rpath',
        ref,
        '--spath',
        spath,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(outdir),
        *extra,
    ]
    res = runner.invoke(app, args)
    return res.exit_code, outdir


def test_files_and_schemas(tmp_path):
    code, outdir = _run(SYN_REF, SYN_VAR, tmp_path)
    assert code == 0
    class_dir = outdir / 'variant'

    bedgraph_lines = (
        (class_dir / 'density.bedGraph')
        .read_text(encoding='utf-8')
        .splitlines()
    )
    assert len(bedgraph_lines) > 0
    for line in bedgraph_lines:
        fields = line.split('\t')
        assert len(fields) == 4
        assert int(fields[1]) < int(fields[2])
        float(fields[3])

    hotspots_lines = (
        (class_dir / 'hotspots.tsv').read_text(encoding='utf-8').splitlines()
    )
    expected_header = (
        'contig\tstart0\tend0\tn_sites\tfold\tq_poisson\tq_nb\tconfidence'
    )
    assert hotspots_lines[0] == expected_header
    assert (class_dir / 'hotspots.bed').is_file()

    schema = json.loads(SCHEMA.read_text(encoding='utf-8'))
    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    jsonschema.Draft202012Validator(schema).validate(run)
    assert run['density']['window'] == 100


def test_window_changes_rows(tmp_path):
    code_a, dir_a = _run(SYN_REF, SYN_VAR, tmp_path / 'default')
    assert code_a == 0
    code_b, dir_b = _run(
        SYN_REF, SYN_VAR, tmp_path / 'w500', '--window', '500'
    )
    assert code_b == 0

    rows_a = (
        (dir_a / 'variant' / 'density.bedGraph')
        .read_text(encoding='utf-8')
        .splitlines()
    )
    rows_b = (
        (dir_b / 'variant' / 'density.bedGraph')
        .read_text(encoding='utf-8')
        .splitlines()
    )
    assert len(rows_a) != len(rows_b)

    run_b = json.loads(
        (dir_b / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    assert run_b['density']['window'] == 500
    assert run_b['parameters']['window'] == 500


def test_poisson_model(tmp_path):
    code, outdir = _run(
        SARS_REF, ALPHA, tmp_path, '--hotspot-model', 'poisson'
    )
    assert code == 0
    class_dir = outdir / 'Alpha'

    lines = (
        (class_dir / 'hotspots.tsv').read_text(encoding='utf-8').splitlines()
    )
    assert len(lines) >= 2
    for row in lines[1:]:
        fields = row.split('\t')
        assert fields[6] == ''
        assert fields[7] == 'possible'

    run = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    assert run['density']['model'] == 'poisson'


def test_bad_window(tmp_path):
    code, _ = _run(SYN_REF, SYN_VAR, tmp_path, '--window', '0')
    assert code == 2


def test_density_nb_rate(tmp_path):
    code, outdir = _run(SYN_REF, SYN_VAR, tmp_path)
    assert code == 0
    data = json.loads(
        (outdir / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    assert 'nb_rate' in data['density']
    if data['density']['nb_fallback']:
        assert data['density']['nb_rate'] is None
    else:
        assert isinstance(data['density']['nb_rate'], float)
        assert data['density']['nb_rate'] > 0
