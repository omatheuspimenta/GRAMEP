import subprocess
import sys

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            '-c',
            'from gramep.cli import app; app()',
            *args,
        ],
        capture_output=True,
        text=True,
    )


def _base_args(cmd: str, save_path: str, *extra: str) -> tuple[str, ...]:
    return (
        cmd,
        '--rpath',
        REF,
        '--spath',
        VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        save_path,
        *extra,
    )


def test_progress_on_stderr_only(tmp_path):
    res = _run_cli(*_base_args('get-mutations', str(tmp_path)))
    assert res.returncode == 0, res.stderr
    assert 'Reading sequences' in res.stderr
    assert 'Reading sequences' not in res.stdout
    assert 'INFO' not in res.stdout
    assert 'Starting' not in res.stdout


def test_progress_line_terminated(tmp_path):
    res = _run_cli(*_base_args('get-mutations', str(tmp_path)))
    assert res.returncode == 0, res.stderr
    lines = [
        line for line in res.stderr.split('\n') if 'Reading sequences' in line
    ]
    assert lines
    for line in lines:
        _, sep, tail = line.rpartition('MB')
        assert sep == 'MB' and tail.strip(' ') == ''


def test_quiet_stderr_empty(tmp_path):
    res = _run_cli(*_base_args('get-mutations', str(tmp_path), '--quiet'))
    assert res.returncode == 0, res.stderr
    assert res.stderr == ''
    assert res.stdout.splitlines()[0] == 'Summary'


def test_summary_table_mutations(tmp_path):
    res = _run_cli(*_base_args('get-mutations', str(tmp_path)))
    assert res.returncode == 0, res.stderr
    rows = [line.split() for line in res.stdout.splitlines()[-10:]]
    assert [r[0] for r in rows] == [
        'Summary',
        'Samples',
        'k',
        'Threshold',
        'Informative',
        'Exclusive',
        'SNP',
        'INS',
        'DEL',
        'Output',
    ]
    assert [r[1] for r in rows[1:-1]] == [
        '20',
        '15',
        '18',
        '3186',
        '30',
        '2',
        '0',
        '0',
    ]
    assert rows[-1][1] == str(tmp_path / 'variant')


def test_summary_table_kmers(tmp_path):
    res = _run_cli(*_base_args('get-only-kmers', str(tmp_path)))
    assert res.returncode == 0, res.stderr
    rows = [line.split() for line in res.stdout.splitlines()[-7:]]
    assert [r[0] for r in rows] == [
        'Summary',
        'Samples',
        'k',
        'Threshold',
        'Informative',
        'Exclusive',
        'Output',
    ]
    assert [r[1] for r in rows[1:-1]] == ['20', '15', '18', '3186', '30']
    assert rows[-1][1] == str(tmp_path / 'variant')
