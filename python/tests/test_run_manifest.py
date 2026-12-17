import hashlib
import json
from pathlib import Path

import jsonschema
from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'
ANN = 'tests/data/syn_snp/annotation.gff3'
SCHEMA = Path('tests/data/run.schema.json')


def _run(outdir: Path, *extra: str) -> dict:
    args = [
        'get-mutations',
        '--rpath',
        REF,
        '--spath',
        VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(outdir),
        *extra,
    ]
    res = runner.invoke(app, args)
    assert res.exit_code == 0, res.output
    raw = (outdir / 'variant' / 'run.json').read_text(encoding='utf-8')
    return json.loads(raw)


def _sha256(path: str) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_schema(tmp_path, monkeypatch):
    schema = json.loads(SCHEMA.read_text(encoding='utf-8'))
    validator = jsonschema.Draft202012Validator(schema)

    monkeypatch.delenv('SOURCE_DATE_EPOCH', raising=False)
    validator.validate(_run(tmp_path / 'live'))

    monkeypatch.setenv('SOURCE_DATE_EPOCH', '1700000000')
    validator.validate(_run(tmp_path / 'repro'))


def test_input_digests(tmp_path):
    run = _run(tmp_path / 'plain')
    assert run['inputs']['reference']['sha256'] == _sha256(REF)
    files = run['inputs']['samples']['files']
    assert len(files) == 1
    assert Path(files[0]['path']).resolve() == Path(VAR).resolve()
    assert files[0]['sha256'] == _sha256(VAR)
    assert run['inputs']['annotation'] is None

    ann_run = _run(tmp_path / 'ann', '--apath', ANN)
    assert ann_run['inputs']['annotation']['sha256'] == _sha256(ANN)


def test_counts(tmp_path):
    run = _run(tmp_path)
    assert run['command'] == 'get-mutations'
    assert run['seed'] == 0
    assert run['counts']['n_events'] == 2
    assert run['counts']['n_signals'] == 0
    assert run['counts']['n_unplaced'] == 0


def test_two_runs_differ_only_in_volatile_fields(tmp_path, monkeypatch):
    monkeypatch.delenv('SOURCE_DATE_EPOCH', raising=False)
    a = _run(tmp_path / 'a')
    b = _run(tmp_path / 'b')
    for run in (a, b):
        assert isinstance(run['wall_seconds'], (int, float))
        assert run['wall_seconds'] >= 0
        assert isinstance(run['peak_rss_bytes'], int)
        assert run['peak_rss_bytes'] > 0
    for key in ('started', 'wall_seconds', 'peak_rss_bytes'):
        a.pop(key)
        b.pop(key)
    assert a == b


def test_source_date_epoch(tmp_path, monkeypatch):
    monkeypatch.setenv('SOURCE_DATE_EPOCH', '1700000000')
    a = _run(tmp_path / 'a')
    b = _run(tmp_path / 'b')
    assert a['started'] == '2023-11-14T22:13:20Z'
    assert a['wall_seconds'] is None
    assert a['peak_rss_bytes'] is None
    da = tmp_path / 'a' / 'variant'
    db = tmp_path / 'b' / 'variant'
    files_a = sorted(p.relative_to(da) for p in da.rglob('*') if p.is_file())
    files_b = sorted(p.relative_to(db) for p in db.rglob('*') if p.is_file())
    assert files_a == files_b
    for rel in files_a:
        assert (da / rel).read_bytes() == (db / rel).read_bytes()
