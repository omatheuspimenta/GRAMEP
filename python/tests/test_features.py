import csv
from pathlib import Path

import numpy as np
import pytest
from typer.testing import CliRunner

from gramep.cli import app
from gramep.config import run_config
from gramep.features import count_matrix

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'
MULTI_DIR = 'tests/data/syn_multi/samples'

runner = CliRunner()


def _exclusive_kmers(tmp_path: Path) -> list[str]:
    args = [
        'get-only-kmers',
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
    ]
    res = runner.invoke(app, args)
    assert res.exit_code == 0, res.output
    tsv_path = tmp_path / 'variant' / 'kmers.tsv'
    with tsv_path.open(encoding='utf-8', newline='') as f:
        rows = csv.DictReader(f, delimiter='\t')
        return [r['kmer'] for r in rows if r['class'] == 'exclusive']


def _fasta_records(path: str) -> list[str]:
    records: list[str] = []
    current: list[str] = []
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current:
                    records.append(''.join(current))
                    current = []
            else:
                current.append(line.upper())
    if current:
        records.append(''.join(current))
    return records


def test_syn_snp_matrix(tmp_path):
    kmers = _exclusive_kmers(tmp_path)
    assert len(kmers) == 30
    cfg = run_config('virus', 15, 1, None, None, None)
    fm = count_matrix(('file', VAR), kmers, cfg)
    assert fm.matrix.shape == (20, 30)
    assert fm.matrix.getnnz(axis=1).tolist() == [30] * 18 + [15] * 2
    assert np.all(fm.matrix.data == 1)
    assert fm.kmers == sorted(kmers)
    assert fm.sample_ids == [f's{i:02d}' for i in range(1, 21)]
    assert fm.sample_classes == ['variant'] * 20

    records = _fasta_records(VAR)
    expected = np.zeros((len(records), len(fm.kmers)), dtype=np.uint32)
    col_index = {kmer: idx for idx, kmer in enumerate(fm.kmers)}
    for row_idx, seq in enumerate(records):
        for pos in range(len(seq) - 15 + 1):
            col = col_index.get(seq[pos : pos + 15])
            if col is not None:
                expected[row_idx, col] += 1
    assert np.array_equal(fm.matrix.toarray(), expected)


def test_numpy_buffers(tmp_path):
    kmers = _exclusive_kmers(tmp_path)
    cfg = run_config('virus', 15, 1, None, None, None)
    fm = count_matrix(('file', VAR), kmers, cfg)
    assert isinstance(fm.matrix.data, np.ndarray)
    assert isinstance(fm.matrix.indices, np.ndarray)
    assert isinstance(fm.matrix.indptr, np.ndarray)
    assert fm.matrix.data.dtype == np.uint32


def test_directory_input():
    cfg = run_config('assembly', 15, 1, None, None, None)
    fm = count_matrix(('directory', MULTI_DIR), ['A' * 15], cfg)
    assert fm.matrix.shape[0] == 20
    expected_ids = sorted(
        p.stem for p in Path(MULTI_DIR).iterdir() if p.is_file()
    )
    assert fm.sample_ids == expected_ids


def test_bad_kmers():
    cfg = run_config('virus', 15, 1, None, None, None)
    for bad in ([], ['ACGT', 'ACG'], ['ACGN']):
        with pytest.raises(ValueError):
            count_matrix(('file', VAR), bad, cfg)
