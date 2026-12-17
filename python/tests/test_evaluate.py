import random
from pathlib import Path

import pytest

from gramep import utilrs
from gramep.config import run_config
from gramep.evaluate import METRICS, evaluate

REF = 'tests/data/syn_classes/reference.fasta'
X = 'tests/data/syn_classes/X.fasta'
Y = 'tests/data/syn_classes/Y.fasta'
CONFIG = run_config('virus', 15, 1, None, None, None)


def _classes(x: str = X, y: str = Y) -> dict[str, str]:
    return {'X': x, 'Y': y}


def _read_fasta(path: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    rec_id: str | None = None
    chunks: list[str] = []
    with open(path, encoding='utf-8') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if rec_id is not None:
                    records.append((rec_id, ''.join(chunks)))
                rec_id = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if rec_id is not None:
        records.append((rec_id, ''.join(chunks)))
    return records


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> str:
    text = ''.join(f'>{rec_id}\n{seq}\n' for rec_id, seq in records)
    path.write_text(text, encoding='utf-8')
    return str(path)


def test_selection_sees_only_training_ids(monkeypatch):
    real = utilrs.exclusive_kmers
    recorded: list[list[str]] = []

    def spy(*args, **kwargs):
        recorded.append(list(kwargs['include_ids']))
        return real(*args, **kwargs)

    monkeypatch.setattr(utilrs, 'exclusive_kmers', spy)
    result = evaluate(_classes(), REF, CONFIG, folds=5, seed=1)
    assert len(recorded) == 2 * len(result.folds)
    for idx, fold in enumerate(result.folds):
        seen = set(recorded[2 * idx]) | set(recorded[2 * idx + 1])
        assert seen.isdisjoint(fold.test_ids)
        assert seen == set(fold.train_ids)


def test_duplicates_never_straddle_folds(tmp_path):
    records = _read_fasta(X)
    records.append(('s01_dup', records[0][1]))
    x_copy = _write_fasta(tmp_path / 'X.fasta', records)
    result = evaluate(_classes(x=x_copy), REF, CONFIG, folds=5, seed=0)
    for fold in result.folds:
        pair = {'s01', 's01_dup'}
        assert pair <= set(fold.train_ids) or pair <= set(fold.test_ids)


def test_separable_classes_score_high():
    result = evaluate(_classes(), REF, CONFIG, seed=0)
    assert result.mean['mcc'] >= 0.9


def test_permuted_labels_score_at_chance(tmp_path):
    records = _read_fasta(X) + _read_fasta(Y)
    random.Random(7).shuffle(records)
    x_perm = _write_fasta(tmp_path / 'X.fasta', records[:20])
    y_perm = _write_fasta(tmp_path / 'Y.fasta', records[20:])
    result = evaluate(_classes(x=x_perm, y=y_perm), REF, CONFIG, seed=0)
    assert result.mean['accuracy'] <= 0.75


def test_metrics_present():
    result = evaluate(_classes(), REF, CONFIG, seed=0)
    assert result.classes == ['X', 'Y']
    assert len(result.folds) == 5
    for idx, fold in enumerate(result.folds):
        assert fold.fold == idx
        assert set(fold.metrics) == set(METRICS)
        assert len(fold.confusion) == 2
        assert all(len(row) == 2 for row in fold.confusion)
        assert sum(sum(row) for row in fold.confusion) == len(fold.test_ids)
    assert set(result.mean) == set(METRICS)
    assert set(result.std) == set(METRICS)


def test_seed_reproducible():
    a = evaluate(_classes(), REF, CONFIG, seed=3)
    b = evaluate(_classes(), REF, CONFIG, seed=3)
    c = evaluate(_classes(), REF, CONFIG, seed=4)
    assert a == b
    assert [f.test_ids for f in a.folds] != [f.test_ids for f in c.folds]


def test_no_scaler_in_new_modules():
    pkg_dir = Path(__file__).resolve().parents[1] / 'gramep'
    forbidden = ('MinMaxScaler', 'train_test_split', 'pickle')
    for name in ('evaluate.py', 'features.py'):
        text = (pkg_dir / name).read_text(encoding='utf-8')
        for token in forbidden:
            assert token not in text


def test_mismatched_class_name():
    with pytest.raises(ValueError):
        evaluate({'Z': X}, REF, CONFIG)
