import json
from pathlib import Path

import pytest

from gramep import utilrs
from gramep.config import run_config

REF = 'tests/data/syn_snp/reference.fasta'
VAR = 'tests/data/syn_snp/variant.fasta'
CONFIG = json.dumps(run_config('virus', 15, 1))


def _fasta_seq_bytes(path: Path) -> int:
    total = 0
    with path.open(encoding='utf-8') as f:
        for line in f:
            if not line.startswith('>'):
                total += len(line.strip())
    return total


def test_progress_increasing(tmp_path):
    seen: list[int] = []
    utilrs.exclusive_kmers(
        REF,
        ('file', VAR),
        CONFIG,
        str(tmp_path),
        progress=seen.append,
    )
    assert seen
    assert all(a < b for a, b in zip(seen, seen[1:]))
    assert seen[-1] == _fasta_seq_bytes(Path(VAR))


def test_progress_mutations(tmp_path):
    seen: list[int] = []
    utilrs.call_mutations(
        REF,
        ('file', VAR),
        CONFIG,
        str(tmp_path),
        progress=seen.append,
    )
    assert seen
    assert all(a < b for a, b in zip(seen, seen[1:]))
    assert seen[-1] == _fasta_seq_bytes(Path(VAR))


def test_progress_error(tmp_path):
    def _boom(_bytes_done: int) -> None:
        raise RuntimeError('stop')

    with pytest.raises(ValueError, match='progress callback failed'):
        utilrs.exclusive_kmers(
            REF,
            ('file', VAR),
            CONFIG,
            str(tmp_path),
            progress=_boom,
        )


def test_no_progress(tmp_path):
    kmers = utilrs.exclusive_kmers(
        REF, ('file', VAR), CONFIG, str(tmp_path / 'a')
    )
    muts = utilrs.call_mutations(
        REF, ('file', VAR), CONFIG, str(tmp_path / 'b')
    )
    assert kmers['n_samples'] == 20
    assert muts['n_events'] == 2


def _lcg_seq(state: int, length: int) -> tuple[str, int]:
    bases: list[str] = []
    for _ in range(length):
        state = (state * 6364136223846793005 + 1442695040888963407) % 2**64
        bases.append('ACGT'[state >> 62])
    seq = ''.join(bases)
    lines = [seq[i : i + 80] for i in range(0, length, 80)]
    return '\n'.join(lines) + '\n', state


def test_progress_steps(tmp_path):
    ref = tmp_path / 'ref.fasta'
    ref_body, _ = _lcg_seq(7, 10_000)
    ref.write_text(f'>ref\n{ref_body}', encoding='utf-8')

    many = tmp_path / 'many.fasta'
    state = 11
    parts: list[str] = []
    for idx in range(1, 5):
        body, state = _lcg_seq(state, 600_000)
        parts.append(f'>s{idx}\n{body}')
    many.write_text(''.join(parts), encoding='utf-8')

    seen: list[int] = []
    utilrs.exclusive_kmers(
        str(ref),
        ('file', str(many)),
        CONFIG,
        str(tmp_path / 'out'),
        progress=seen.append,
    )
    assert len(seen) >= 2
    assert all(a < b for a, b in zip(seen, seen[1:]))
    assert seen[-1] == 2_400_000
