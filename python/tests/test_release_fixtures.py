import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

SYN_SNP_REF = 'tests/data/syn_snp/reference.fasta'
SYN_SNP_VAR = 'tests/data/syn_snp/variant.fasta'
SYN_MULTI_REF = 'tests/data/syn_multi/reference.fasta'
SYN_MULTI_DIR = 'tests/data/syn_multi/samples'
SYN_INDEL_REF = 'tests/data/syn_indel/reference.fasta'
SYN_INDEL_VAR = 'tests/data/syn_indel/variant.fasta'
SYN_EDGE = Path('tests/data/syn_edge')


def _gramep(*args: str) -> subprocess.CompletedProcess[str]:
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


def _counts(class_dir: Path) -> dict[str, int]:
    data = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    return data['counts']


def _histogram(class_dir: Path) -> dict[int, int]:
    path = class_dir / 'threshold.tsv'
    with path.open(encoding='utf-8', newline='') as f:
        return {
            int(r['count_value']): int(r['n_kmers'])
            for r in csv.DictReader(f, delimiter='\t')
        }


def _mutations(
    class_dir: Path,
) -> list[tuple[str, int, str, str, str, int, int]]:
    path = class_dir / 'mutations.tsv'
    with path.open(encoding='utf-8', newline='') as f:
        return [
            (
                r['contig'],
                int(r['pos']),
                r['ref'],
                r['alt'],
                r['type'],
                int(r['n_samples']),
                int(r['n_total']),
            )
            for r in csv.DictReader(f, delimiter='\t')
        ]


def _read_fasta(path: Path) -> str:
    chunks: list[str] = []
    seen = False
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('>'):
            if seen:
                break
            seen = True
        elif line:
            chunks.append(line.strip())
    return ''.join(chunks)


def test_syn_snp(tmp_path: Path) -> None:
    mut_out = tmp_path / 'mut'
    res = _gramep(
        'get-mutations',
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--no-interactive',
        '--save-path',
        str(mut_out),
    )
    assert res.returncode == 0, res.stderr
    cdir = mut_out / 'variant'
    counts = _counts(cdir)
    assert counts['n_distinct_kmers'] == 4716
    assert counts['threshold'] == 18
    assert counts['n_informative'] == 3186
    assert counts['n_exclusive'] == 30
    expected_hist = {20: 1656, 19: 1500, 18: 30, 2: 30, 1: 1500}
    assert _histogram(cdir) == expected_hist

    with (cdir / 'kmers.tsv').open(encoding='utf-8', newline='') as f:
        excl = [
            int(r['count'])
            for r in csv.DictReader(f, delimiter='\t')
            if r['class'] == 'exclusive'
        ]
    assert len(excl) == 30
    assert excl.count(20) == 15
    assert excl.count(18) == 15
    assert _mutations(cdir) == [
        ('syn_ref', 3050, 'A', 'C', 'SNP', 20, 20),
        ('syn_ref', 3100, 'C', 'G', 'SNP', 18, 20),
    ]

    tot_out = tmp_path / 'tot'
    res_tot = _gramep(
        'get-only-kmers',
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--frequency',
        'total',
        '--save-path',
        str(tot_out),
    )
    assert res_tot.returncode == 0, res_tot.stderr
    assert _histogram(tot_out / 'variant') == expected_hist


def test_syn_multi_canonical(tmp_path: Path) -> None:
    res = _gramep(
        'get-mutations',
        '--rpath',
        SYN_MULTI_REF,
        '--spath',
        SYN_MULTI_DIR,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--no-interactive',
        '--save-path',
        str(tmp_path),
    )
    assert res.returncode == 0, res.stderr
    cdir = tmp_path / 'samples'
    counts = _counts(cdir)
    assert counts['n_distinct_kmers'] == 4679
    assert counts['threshold'] == 18
    assert counts['n_exclusive'] == 30
    assert _mutations(cdir) == [
        ('chrC', 850, 'A', 'C', 'SNP', 20, 20),
        ('chrC', 900, 'C', 'G', 'SNP', 18, 20),
    ]


def test_syn_multi_stranded(tmp_path: Path) -> None:
    res = _gramep(
        'get-only-kmers',
        '--rpath',
        SYN_MULTI_REF,
        '--spath',
        SYN_MULTI_DIR,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--stranded',
        '--save-path',
        str(tmp_path),
    )
    assert res.returncode == 0, res.stderr
    counts = _counts(tmp_path / 'samples')
    assert counts['n_distinct_kmers'] == 4679
    assert counts['threshold'] == 18
    assert counts['n_exclusive'] == 1016


def test_syn_indel(tmp_path: Path) -> None:
    res = _gramep(
        'get-mutations',
        '--rpath',
        SYN_INDEL_REF,
        '--spath',
        SYN_INDEL_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--no-interactive',
        '--save-path',
        str(tmp_path),
    )
    assert res.returncode == 0, res.stderr
    cdir = tmp_path / 'variant'
    vcf_lines = (cdir / 'mutations.vcf').read_text(encoding='utf-8')
    rows = []
    for line in vcf_lines.splitlines():
        if line and not line.startswith('#'):
            cols = line.split('\t')
            info = dict(kv.split('=', 1) for kv in cols[7].split(';'))
            rows.append(
                (
                    int(cols[1]),
                    cols[3],
                    cols[4],
                    info['TYPE'],
                    info['AC'],
                    info['AN'],
                )
            )
    assert rows == [
        (999, 'CACG', 'C', 'DEL', '20', '20'),
        (2000, 'A', 'AACG', 'INS', '20', '20'),
    ]
    consensus = _read_fasta(cdir / 'consensus.fasta')
    assert consensus == _read_fasta(Path(SYN_INDEL_VAR))


@pytest.mark.parametrize(
    ('filename', 'cls'),
    [
        ('lower.fasta', 'lower'),
        ('rna.fasta', 'rna'),
        ('variant.fasta.gz', 'variant'),
        ('B.1.1.7.fasta', 'B.1.1.7'),
    ],
)
def test_syn_edge_equal(tmp_path: Path, filename: str, cls: str) -> None:
    res = _gramep(
        'get-only-kmers',
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        str(SYN_EDGE / filename),
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--save-path',
        str(tmp_path),
    )
    assert res.returncode == 0, res.stderr
    counts = _counts(tmp_path / cls)
    assert counts['n_distinct_kmers'] == 4716
    assert counts['threshold'] == 18
    assert counts['n_exclusive'] == 30


@pytest.mark.parametrize(
    ('rpath', 'spath'),
    [
        (SYN_SNP_REF, str(SYN_EDGE / 'empty.fasta')),
        (SYN_SNP_REF, str(SYN_EDGE / 'not_fasta.txt')),
        (SYN_SNP_REF, str(SYN_EDGE / 'short.fasta')),
        (str(SYN_EDGE / 'short.fasta'), SYN_SNP_VAR),
    ],
)
def test_syn_edge_errors(tmp_path: Path, rpath: str, spath: str) -> None:
    res = _gramep(
        'get-only-kmers',
        '--rpath',
        rpath,
        '--spath',
        spath,
        '-w',
        '15',
        '-s',
        '1',
        '--quiet',
        '--save-path',
        str(tmp_path),
    )
    assert res.returncode == 2, res.stderr
    err_lines = [
        line for line in res.stderr.splitlines() if line.startswith('Error:')
    ]
    assert err_lines, res.stderr
