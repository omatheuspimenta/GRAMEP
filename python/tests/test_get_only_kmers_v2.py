import csv
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

from gramep import utilrs
from gramep.cli import app

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
EDGE = 'tests/data/syn_edge/'
REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
VOCS = 'data/VOCs/'
GOLDEN = Path(__file__).resolve().parent / 'golden' / 'v1'

_VIRUS_CONFIG = {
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
VIRUS_CONFIG = json.dumps(_VIRUS_CONFIG)


def _only_kmers(ref: str, spath: str, save: str, *extra: str) -> list[str]:
    return [
        'get-only-kmers',
        '--rpath',
        ref,
        '--spath',
        spath,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        save,
        *extra,
    ]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def _exclusive(kmers_tsv: Path) -> set[str]:
    return {
        row['kmer']
        for row in _read_tsv(kmers_tsv)
        if row['class'] == 'exclusive'
    }


def test_counts_syn_snp(tmp_path):
    summary = utilrs.exclusive_kmers(
        SYN_REF, ('file', SYN_VAR), VIRUS_CONFIG, str(tmp_path)
    )
    expected = {
        'threshold': 18,
        'n_informative': 3186,
        'n_exclusive': 30,
        'n_samples': 20,
        'k': 15,
    }
    assert {key: summary[key] for key in expected} == expected
    assert summary['k_reason'] is None
    assert summary['warnings'] == [
        'low confidence: mean Jaccard 0.650 at n = 10 is below 0.9'
    ]


def test_kmers_tsv_schema(tmp_path):
    utilrs.exclusive_kmers(
        SYN_REF, ('file', SYN_VAR), VIRUS_CONFIG, str(tmp_path)
    )
    tsv_path = tmp_path / 'variant' / 'kmers.tsv'
    lines = tsv_path.read_text(encoding='utf-8').splitlines()
    assert lines[0] == 'kmer\tcount\tclass'
    rows = _read_tsv(tsv_path)
    assert {r['class'] for r in rows} == {
        'exclusive',
        'informative_shared',
        'below_threshold',
    }
    assert sum(1 for r in rows if r['class'] == 'exclusive') == 30
    kmers = [r['kmer'] for r in rows]
    assert kmers == sorted(kmers)


def test_threshold_tsv(tmp_path):
    utilrs.exclusive_kmers(
        SYN_REF, ('file', SYN_VAR), VIRUS_CONFIG, str(tmp_path)
    )
    rows = _read_tsv(tmp_path / 'variant' / 'threshold.tsv')
    assert len(rows) == 5
    for row in rows:
        expected = '1' if int(row['count_value']) >= 18 else '0'
        assert row['selected'] == expected


def test_cli_options(tmp_path):
    cases = [
        ('a', ['--preset', 'virus']),
        ('b', ['--stranded']),
        ('c', ['--canonical', '--frequency', 'total']),
        ('d', ['--ambiguous', 'drop-sequence']),
    ]
    for name, extra in cases:
        args = _only_kmers(SYN_REF, SYN_VAR, str(tmp_path / name), *extra)
        result = runner.invoke(app, args)
        assert result.exit_code == 0
        lines = result.output.splitlines()
        assert any(line.startswith('Preset:') for line in lines)


def test_lowercase_and_rna_inputs(tmp_path):
    runs = [
        (SYN_VAR, 'v', 'variant'),
        (EDGE + 'lower.fasta', 'l', 'lower'),
        (EDGE + 'rna.fasta', 'r', 'rna'),
    ]
    sets = []
    for spath, subdir, cls in runs:
        args = _only_kmers(SYN_REF, spath, str(tmp_path / subdir))
        result = runner.invoke(app, args)
        assert result.exit_code == 0
        sets.append(_exclusive(tmp_path / subdir / cls / 'kmers.tsv'))
    assert len(sets[0]) == 30
    assert sets[0] == sets[1] == sets[2]


@pytest.mark.parametrize(
    ('spath', 'word'),
    [
        (EDGE + 'empty.fasta', '15'),
        (EDGE + 'short.fasta', '15'),
        (EDGE + 'not_fasta.txt', '15'),
        ('tests/data/syn_edge/missing.fasta', '15'),
    ],
)
def test_input_errors_do_not_crash(spath, word, tmp_path):
    cmd = [
        sys.executable,
        '-c',
        'from gramep.cli import app; app()',
        'get-only-kmers',
        '--rpath',
        SYN_REF,
        '--spath',
        spath,
        '-w',
        word,
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    assert res.returncode == 2
    combined = res.stdout + res.stderr
    assert spath in combined


@pytest.mark.parametrize(
    'variant', ['Alpha', 'Beta', 'Delta', 'Gamma', 'Omicron']
)
def test_equivalence_with_legacy(variant, tmp_path):
    args = [
        'get-only-kmers',
        '--rpath',
        REF_PATH,
        '--spath',
        VOCS + variant + '.fasta',
        '-w',
        '10',
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
        '--preset',
        'virus',
        '--frequency',
        'total',
        '--ambiguous',
        'drop-sequence',
    ]
    result = runner.invoke(app, args)
    assert result.exit_code == 0
    new = _exclusive(tmp_path / variant / 'kmers.tsv')
    raw = (GOLDEN / f'{variant}_exclusive.txt').read_text(encoding='utf-8')
    old = set(raw.split())
    if new != old:
        pytest.fail(
            f'{variant}: only in new={sorted(new - old)}, '
            f'only in old={sorted(old - new)}'
        )


def test_callable_rule_rescues_masked_carriers_kmers(tmp_path):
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
    args = _only_kmers(str(ref_path), str(cls_path), str(out_dir))
    result = runner.invoke(app, args)
    assert result.exit_code == 0
    cls_dir = out_dir / 'cls'
    run_data = json.loads((cls_dir / 'run.json').read_text(encoding='utf-8'))
    counts = run_data['counts']
    assert counts['threshold'] == 10
    assert counts['n_exclusive'] == 0
    assert counts['n_rescued'] == 15
    assert counts['max_ambiguous_samples'] == 7
    kmers = _read_tsv(cls_dir / 'kmers.tsv')
    rescued = [r for r in kmers if r['class'] == 'exclusive_callable']
    assert len(rescued) == 15
    assert all(r['count'] == '3' for r in rescued)
    stability = _read_tsv(cls_dir / 'stability.tsv')
    assert stability[-1]['n_samples'] == '10'
    assert stability[-1]['n_exclusive'] == '15'


def test_callable_rule_reports_zero_without_ambiguity(tmp_path):
    rng = random.Random(7)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    alt = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
    carrier = ref[:1499] + alt[ref[1499]] + ref[1500:]
    ref_path = tmp_path / 'ref.fasta'
    ref_path.write_text(f'>r\n{ref}\n', encoding='utf-8')
    records = [f'>r{i}\n{ref}\n' for i in range(7)]
    records += [f'>c{i}\n{carrier}\n' for i in range(3)]
    cls_path = tmp_path / 'cls.fasta'
    cls_path.write_text(''.join(records), encoding='utf-8')
    out_dir = tmp_path / 'out'
    args = _only_kmers(str(ref_path), str(cls_path), str(out_dir))
    result = runner.invoke(app, args)
    assert result.exit_code == 0
    cls_dir = out_dir / 'cls'
    run_data = json.loads((cls_dir / 'run.json').read_text(encoding='utf-8'))
    counts = run_data['counts']
    assert counts['n_rescued'] == 0
    assert counts['max_ambiguous_samples'] == 0
    kmers = _read_tsv(cls_dir / 'kmers.tsv')
    assert not any(r['class'] == 'exclusive_callable' for r in kmers)
