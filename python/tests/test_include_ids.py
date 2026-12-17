import json
from pathlib import Path

import pytest

from gramep import utilrs
from gramep.config import run_config

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
MULTI_REF = 'tests/data/syn_multi/reference.fasta'
MULTI_DIR = 'tests/data/syn_multi/samples'


def _write_subset_fasta(src: Path, dst: Path, ids: set[str]) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    kept: list[str] = []
    keep = False
    with src.open(encoding='utf-8') as f:
        for line in f:
            if line.startswith('>'):
                rec_id = line[1:].strip().split()[0]
                keep = rec_id in ids
            if keep:
                kept.append(line)
    dst.write_text(''.join(kept), encoding='utf-8')


def test_subset_equals_smaller_file(tmp_path):
    ids = [f's{i:02d}' for i in range(1, 11)]
    cfg = json.dumps(run_config('virus', 15, 1, None, None, None))
    res_a = utilrs.exclusive_kmers(
        SYN_REF,
        ('file', SYN_VAR),
        cfg,
        str(tmp_path / 'a'),
        preset='virus',
        include_ids=ids,
    )
    sub_fasta = tmp_path / 'sub' / 'variant.fasta'
    _write_subset_fasta(Path(SYN_VAR), sub_fasta, set(ids))
    res_b = utilrs.exclusive_kmers(
        SYN_REF,
        ('file', str(sub_fasta)),
        cfg,
        str(tmp_path / 'b'),
        preset='virus',
    )
    assert res_a['n_samples'] == 10
    assert res_b['n_samples'] == 10
    for name in ('kmers.tsv', 'threshold.tsv'):
        bytes_a = (tmp_path / 'a' / 'variant' / name).read_bytes()
        bytes_b = (tmp_path / 'b' / 'variant' / name).read_bytes()
        assert bytes_a == bytes_b


def test_unknown_id(tmp_path):
    cfg = json.dumps(run_config('virus', 15, 1, None, None, None))
    with pytest.raises(ValueError, match=r'unknown sample id\(s\): s98, s99'):
        utilrs.exclusive_kmers(
            SYN_REF,
            ('file', SYN_VAR),
            cfg,
            str(tmp_path),
            preset='virus',
            include_ids=['s01', 's02', 's99', 's98'],
        )


def test_directory_layout(tmp_path):
    cfg = json.dumps(run_config('assembly', 15, 1, None, None, None))
    res = utilrs.exclusive_kmers(
        MULTI_REF,
        ('directory', MULTI_DIR),
        cfg,
        str(tmp_path),
        preset='assembly',
        include_ids=['s01', 's02', 's03'],
    )
    assert res['n_samples'] == 3


def test_too_few_included(tmp_path):
    cfg = json.dumps(run_config('virus', 15, 1, None, None, None))
    with pytest.raises(ValueError):
        utilrs.exclusive_kmers(
            SYN_REF,
            ('file', SYN_VAR),
            cfg,
            str(tmp_path),
            preset='virus',
            include_ids=['s01'],
        )
