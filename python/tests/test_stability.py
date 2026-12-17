import csv
import json
from pathlib import Path

import jsonschema
from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'
SCHEMA = Path('tests/data/run.schema.json')
HEADER = 'n_samples\treplicate\tthreshold\tn_exclusive\tjaccard_to_full'


def _run_only_kmers(spath: str | Path, outdir: Path):
    args = [
        'get-only-kmers',
        '--rpath',
        REF,
        '--spath',
        str(spath),
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(outdir),
    ]
    return runner.invoke(app, args)


def _first_records(fasta: Path, count: int) -> str:
    lines: list[str] = []
    seen = 0
    for line in fasta.read_text(encoding='utf-8').splitlines(keepends=True):
        if line.startswith('>'):
            seen += 1
            if seen > count:
                break
        lines.append(line)
    return ''.join(lines)


def test_stability_table(tmp_path):
    res = _run_only_kmers(VAR, tmp_path)
    assert res.exit_code == 0, res.output

    tsv_path = tmp_path / 'variant' / 'stability.tsv'
    lines = tsv_path.read_text(encoding='utf-8').splitlines()
    assert lines[0] == HEADER
    with tsv_path.open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == 41
    assert rows[-1]['n_samples'] == '20'
    assert rows[-1]['jaccard_to_full'] == '1.000000'

    ten_jaccards = [
        float(r['jaccard_to_full']) for r in rows if r['n_samples'] == '10'
    ]
    assert len(ten_jaccards) == 10
    assert sum(ten_jaccards) / len(ten_jaccards) >= 0.5

    schema = json.loads(SCHEMA.read_text(encoding='utf-8'))
    validator = jsonschema.Draft202012Validator(schema)
    run = json.loads(
        (tmp_path / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    validator.validate(run)
    assert run['stability']['pool'] == 20
    assert run['stability']['scale'] == 1.0


def test_same_seed_same_table(tmp_path):
    res_a = _run_only_kmers(VAR, tmp_path / 'a')
    res_b = _run_only_kmers(VAR, tmp_path / 'b')
    assert res_a.exit_code == 0, res_a.output
    assert res_b.exit_code == 0, res_b.output
    a = (tmp_path / 'a' / 'variant' / 'stability.tsv').read_bytes()
    b = (tmp_path / 'b' / 'variant' / 'stability.tsv').read_bytes()
    assert a == b


def test_two_samples_low_confidence(tmp_path):
    pair = tmp_path / 'pair.fasta'
    pair.write_text(_first_records(Path(VAR), 2), encoding='utf-8')
    outdir = tmp_path / 'out'
    res = _run_only_kmers(pair, outdir)
    assert res.exit_code == 0, res.output
    assert 'Warning: low confidence' in res.output

    tsv_path = outdir / 'pair' / 'stability.tsv'
    with tsv_path.open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == 1

    run = json.loads(
        (outdir / 'pair' / 'run.json').read_text(encoding='utf-8')
    )
    assert len(run['warnings']) == 1
    assert run['warnings'][0].startswith('low confidence')


def test_one_sample_stops(tmp_path):
    single = tmp_path / 'single.fasta'
    single.write_text(_first_records(Path(VAR), 1), encoding='utf-8')
    res = _run_only_kmers(single, tmp_path / 'out')
    assert res.exit_code == 2
