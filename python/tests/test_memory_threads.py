import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from gramep import utilrs
from gramep.cli import app

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'


def _config(**overrides) -> str:
    cfg = {
        'k': {'fixed': 15},
        'step': 1,
        'strand': 'stranded',
        'frequency': 'prevalence',
        'ambiguous': 'skip-kmer',
        'layout': 'records-are-samples',
        'threads': None,
        'memory_bytes': None,
        'seed': 0,
    }
    cfg.update(overrides)
    return json.dumps(cfg)


def _run(tmp: Path, **overrides) -> Path:
    utilrs.exclusive_kmers(
        SYN_REF, ('file', SYN_VAR), _config(**overrides), str(tmp)
    )
    return tmp / 'variant'


def _read(d: Path, name: str) -> bytes:
    return (d / name).read_bytes()


def test_threads_identical(tmp_path):
    d1 = _run(tmp_path / 't1', threads=1)
    d4 = _run(tmp_path / 't4', threads=4)
    assert _read(d1, 'kmers.tsv') == _read(d4, 'kmers.tsv')
    assert _read(d1, 'threshold.tsv') == _read(d4, 'threshold.tsv')


def test_memory_identical(tmp_path):
    dd = _run(tmp_path / 'd')
    dm = _run(tmp_path / 'm', memory_bytes=1024)
    assert _read(dd, 'kmers.tsv') == _read(dm, 'kmers.tsv')
    assert _read(dd, 'threshold.tsv') == _read(dm, 'threshold.tsv')
    rd = json.loads((dd / 'run.json').read_text(encoding='utf-8'))
    rm = json.loads((dm / 'run.json').read_text(encoding='utf-8'))
    assert rd['peak_tmp_bytes'] == 0
    assert rm['peak_tmp_bytes'] > 0


def test_spill_directory_removed(tmp_path):
    _run(tmp_path, memory_bytes=1024)
    assert sorted(p.name for p in tmp_path.iterdir()) == ['variant']


def test_run_json_resources(tmp_path, monkeypatch):
    monkeypatch.delenv('SOURCE_DATE_EPOCH', raising=False)
    d = _run(tmp_path)
    run = json.loads((d / 'run.json').read_text(encoding='utf-8'))
    assert isinstance(run['peak_rss_bytes'], int)
    assert run['peak_rss_bytes'] > 0
    assert isinstance(run['peak_tmp_bytes'], int)


def test_zero_threads_rejected(tmp_path):
    with pytest.raises(ValueError, match='at least 1'):
        _run(tmp_path, threads=0)


def test_parse_memory():
    from gramep.config import parse_memory

    assert parse_memory('64M') == 64 * 2**20
    assert parse_memory('2G') == 2 * 2**30
    assert parse_memory('1K') == 1024
    assert parse_memory('512') == 512
    assert parse_memory('64m') == 64 * 2**20
    assert parse_memory('1GB') == 2**30
    assert parse_memory(' 3T ') == 3 * 2**40
    for bad in ('abc', '', '1.5G', '-1', '0', '10X'):
        with pytest.raises(ValueError):
            parse_memory(bad)


def test_cli_invalid_memory(tmp_path):
    args = [
        'get-only-kmers',
        '--rpath',
        SYN_REF,
        '--spath',
        SYN_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
        '--memory',
        'abc',
    ]
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert 'abc' in result.output


def test_cli_memory_threads(tmp_path):
    base = [
        'get-only-kmers',
        '--rpath',
        SYN_REF,
        '--spath',
        SYN_VAR,
        '-w',
        '15',
        '-s',
        '1',
    ]
    res_a = runner.invoke(app, [*base, '--save-path', str(tmp_path / 'a')])
    res_b = runner.invoke(
        app,
        [
            *base,
            '--save-path',
            str(tmp_path / 'b'),
            '--memory',
            '1K',
            '--threads',
            '4',
        ],
    )
    assert res_a.exit_code == 0
    assert res_b.exit_code == 0
    da = tmp_path / 'a' / 'variant'
    db = tmp_path / 'b' / 'variant'
    assert _read(da, 'kmers.tsv') == _read(db, 'kmers.tsv')
    assert _read(da, 'threshold.tsv') == _read(db, 'threshold.tsv')
    run_b = json.loads((db / 'run.json').read_text(encoding='utf-8'))
    assert run_b['parameters']['memory_bytes'] == 1024
    assert run_b['parameters']['threads'] == 4
