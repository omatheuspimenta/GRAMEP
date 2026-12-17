import csv
import json
import re
from pathlib import Path

import jsonschema
from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'
SCHEMA = Path('tests/data/run.schema.json')
_K_LINE_RE = re.compile(r'^k = (\d+) \(auto: (plateau|no plateau)\)$')


def _find_k_line(output: str) -> re.Match[str] | None:
    for line in output.splitlines():
        match = _K_LINE_RE.match(line)
        if match is not None:
            return match
    return None


def test_auto_on_syn_snp(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF,
            '--spath',
            VAR,
            '-w',
            'auto',
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
        ],
    )
    assert res.exit_code == 0, res.output
    match = _find_k_line(res.output)
    assert match is not None, res.output
    k = int(match.group(1))
    assert 11 <= k <= 31 and k % 2 == 1

    run = json.loads(
        (tmp_path / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    schema = json.loads(SCHEMA.read_text(encoding='utf-8'))
    jsonschema.Draft202012Validator(schema).validate(run)
    assert run['k_selection']['mode'] == 'auto'
    assert run['k_selection']['value'] == k
    assert run['parameters']['k'] == {'fixed': k}

    tsv_path = tmp_path / 'variant' / 'mutations.tsv'
    with tsv_path.open(encoding='utf-8', newline='') as fh:
        rows = {
            (row['pos'], row['ref'], row['alt'])
            for row in csv.DictReader(fh, delimiter='\t')
        }
    assert ('3050', 'A', 'C') in rows
    assert ('3100', 'C', 'G') in rows


def test_fixed_word_bypasses_search(tmp_path):
    res = runner.invoke(
        app,
        [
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
            str(tmp_path),
        ],
    )
    assert res.exit_code == 0, res.output
    assert not any(line.startswith('k = ') for line in res.output.splitlines())
    run = json.loads(
        (tmp_path / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    assert run['k_selection'] == {
        'mode': 'fixed',
        'value': 15,
        'reason': None,
        'evaluated': [],
    }


def test_get_only_kmers_auto(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-only-kmers',
            '--rpath',
            REF,
            '--spath',
            VAR,
            '-w',
            'auto',
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
        ],
    )
    assert res.exit_code == 0, res.output
    assert _find_k_line(res.output) is not None, res.output


def test_bad_word(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF,
            '--spath',
            VAR,
            '-w',
            'abc',
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
        ],
    )
    assert res.exit_code == 2
    assert '--word' in res.output
