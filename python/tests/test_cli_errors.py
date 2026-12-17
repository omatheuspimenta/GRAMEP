import pytest
from typer.testing import CliRunner

from gramep.cli import app
from gramep.errors import DEFAULT_HINT, ISSUES_URL, hint_for

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'


def _check(result, code: int) -> None:
    assert result.exit_code == code, result.output
    lines = result.output.splitlines()
    err_lines = [
        i for i, line in enumerate(lines) if line.startswith('Error:')
    ]
    assert len(err_lines) == 1, result.output
    idx = err_lines[0]
    assert idx + 1 < len(lines), result.output
    assert lines[idx + 1].startswith('Hint:'), result.output
    assert 'Traceback' not in result.output


def _cmd(
    rpath: str, spath: str, save: str, word: str = '15', *extra: str
) -> list[str]:
    return [
        'get-only-kmers',
        '--rpath',
        rpath,
        '--spath',
        spath,
        '-w',
        word,
        '-s',
        '1',
        '--save-path',
        save,
        *extra,
    ]


@pytest.mark.parametrize(
    'case',
    [
        'missing_ref',
        'empty_samples',
        'not_fasta',
        'bad_word',
        'single_sample',
        'unknown_preset',
        'existing_output',
        'short_ref',
    ],
)
def test_user_errors(case, tmp_path):
    save = str(tmp_path / 'out')
    if case == 'missing_ref':
        args = _cmd(str(tmp_path / 'missing.fasta'), SYN_VAR, save)
    elif case == 'empty_samples':
        empty = tmp_path / 'empty.fasta'
        empty.write_text('', encoding='utf-8')
        args = _cmd(SYN_REF, str(empty), save)
    elif case == 'not_fasta':
        bad = tmp_path / 'bad.txt'
        bad.write_text('hello world\n', encoding='utf-8')
        args = _cmd(SYN_REF, str(bad), save)
    elif case == 'bad_word':
        args = _cmd(SYN_REF, SYN_VAR, save, word='2')
    elif case == 'single_sample':
        single = tmp_path / 'single.fasta'
        single.write_text('>s1\n' + 'ACGT' * 10 + '\n', encoding='utf-8')
        args = _cmd(SYN_REF, str(single), save)
    elif case == 'unknown_preset':
        args = _cmd(SYN_REF, SYN_VAR, save, '15', '--preset', 'plant')
    elif case == 'existing_output':
        args = _cmd(SYN_REF, SYN_VAR, save)
        first = runner.invoke(app, args)
        assert first.exit_code == 0, first.output
    elif case == 'short_ref':
        args = _cmd('tests/data/syn_edge/short.fasta', SYN_VAR, save)
    else:
        raise AssertionError(f'unhandled case: {case}')

    result = runner.invoke(app, args)
    _check(result, 2)
    if case == 'short_ref':
        assert 'shorter than k = 15' in result.output
        assert (
            'Hint: Use a smaller --word or remove the short sequences.'
            in result.output
        )


def test_unexpected_error(monkeypatch, tmp_path):
    def _boom(**kwargs):
        raise RuntimeError('boom')

    monkeypatch.setattr('gramep.cli._get_exclusive_kmers', _boom)
    result = runner.invoke(app, _cmd(SYN_REF, SYN_VAR, str(tmp_path / 'out')))
    _check(result, 1)
    assert ISSUES_URL in result.output


def test_hint_rules():
    cases = [
        (
            'cannot read /x: No such file',
            'Check that the path exists and that the file can be read.',
        ),
        (
            'input file /x is empty',
            'Give a FASTA file with at least one sequence.',
        ),
        (
            '/x is not a FASTA file: missing >',
            'GRAMEP reads FASTA files, plain or gzip-compressed.',
        ),
        (
            'invalid k-mer size 2: k must be between 3 and 64',
            'Use --word with a value from 3 to 64, or --word auto.',
        ),
        (
            'sequence s1 has length 5, shorter than k = 15',
            'Use a smaller --word or remove the short sequences.',
        ),
        (
            'no samples were found in the input',
            'Check that the sample path holds FASTA records or files.',
        ),
        (
            'class A has too few samples (1)',
            'Each class needs at least two samples.',
        ),
        (
            'class x has too few samples (1) (input: a.fasta)',
            'Each class needs at least two samples.',
        ),
        (
            'step 2 is not supported by get-mutations; use --step 1',
            'Use --step 1.',
        ),
        (
            'unknown sample id(s): x',
            'Check the sample ids against the FASTA headers or file names.',
        ),
        (
            'output already exists: /tmp/out',
            'Use --force to overwrite it, or choose another --save-path.',
        ),
        (
            "unknown preset 'plant'",
            'Use --preset virus or --preset assembly.',
        ),
        ('something else', DEFAULT_HINT),
    ]
    for message, expected in cases:
        assert hint_for(message) == expected
