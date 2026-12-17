"""Cross-validated evaluation with per-fold k-mer selection."""

import csv
import gzip
import hashlib
import json
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, vstack
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
)
from sklearn.model_selection import StratifiedGroupKFold

from gramep import utilrs
from gramep.features import count_matrix
from gramep.naming import class_name

METRICS = ('accuracy', 'balanced_accuracy', 'f1_macro', 'mcc')


@dataclass(frozen=True)
class FoldResult:
    """Evaluation outcome for a single cross-validation fold."""

    fold: int
    train_ids: list[str]
    test_ids: list[str]
    n_features: int
    metrics: dict[str, float]
    confusion: list[list[int]]


@dataclass(frozen=True)
class EvalResult:
    """Aggregated cross-validation results across all folds."""

    classes: list[str]
    folds: list[FoldResult]
    mean: dict[str, float]
    std: dict[str, float]


def _read_fasta(path: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    rec_id: str | None = None
    chunks: list[str] = []
    opener = gzip.open if str(path).lower().endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if rec_id is not None:
                    records.append((rec_id, ''.join(chunks)))
                parts = line[1:].strip().split()
                if not parts:
                    raise ValueError(f'empty FASTA header in {path!r}')
                rec_id = parts[0]
                chunks = []
            elif rec_id is None:
                raise ValueError(f'sequence before header in {path!r}')
            else:
                chunks.append(line.upper())
    if rec_id is not None:
        records.append((rec_id, ''.join(chunks)))
    return records


def _collect_samples(
    classes: dict[str, str], sorted_classes: list[str]
) -> tuple[list[str], list[str], list[str]]:
    sample_ids: list[str] = []
    labels: list[str] = []
    groups: list[str] = []
    seen_ids: set[str] = set()
    for cls in sorted_classes:
        path = classes[cls]
        if class_name(path) != cls:
            raise ValueError(f'class {cls!r} does not match file {path!r}')
        for rec_id, seq in _read_fasta(path):
            if rec_id in seen_ids:
                raise ValueError(f'duplicate sample id {rec_id}')
            seen_ids.add(rec_id)
            digest = hashlib.sha1(seq.encode('utf-8')).hexdigest()
            sample_ids.append(rec_id)
            labels.append(cls)
            groups.append(digest)
    return sample_ids, labels, groups


def _read_exclusive_kmers(tsv_path: Path) -> set[str]:
    with tsv_path.open(encoding='utf-8', newline='') as f:
        rows = csv.DictReader(f, delimiter='\t')
        return {row['kmer'] for row in rows if row['class'] == 'exclusive'}


def _select_features(
    classes: dict[str, str],
    sorted_classes: list[str],
    reference: str,
    config_json: str,
    preset: str,
    train_by_class: dict[str, list[str]],
    fold: int,
) -> list[str]:
    union: set[str] = set()
    with tempfile.TemporaryDirectory() as tmpdir:
        for cls in sorted_classes:
            cls_ids = train_by_class[cls]
            if len(cls_ids) < 2:
                msg = f'class {cls!r} has < 2 training samples in fold {fold}'
                raise ValueError(msg)
            utilrs.exclusive_kmers(
                reference,
                ('file', classes[cls]),
                config_json,
                tmpdir,
                preset,
                include_ids=cls_ids,
            )
            tsv_path = Path(tmpdir) / cls / 'kmers.tsv'
            union.update(_read_exclusive_kmers(tsv_path))
    return sorted(union)


def _feature_matrix(
    classes: dict[str, str],
    sorted_classes: list[str],
    features: list[str],
    config: dict,
    sample_ids: list[str],
) -> tuple[csr_matrix, dict[str, int]]:
    if not features:
        matrix = csr_matrix((len(sample_ids), 1), dtype=np.uint32)
        row_of = {sid: idx for idx, sid in enumerate(sample_ids)}
        return matrix, row_of
    fms = [
        count_matrix(('file', classes[cls]), features, config)
        for cls in sorted_classes
    ]
    matrix = vstack([fm.matrix for fm in fms], format='csr')
    stacked_ids = [sid for fm in fms for sid in fm.sample_ids]
    row_of = {sid: idx for idx, sid in enumerate(stacked_ids)}
    return matrix, row_of


def _score_fold(
    y_test: list[str], y_pred: np.ndarray, sorted_classes: list[str]
) -> tuple[dict[str, float], list[list[int]]]:
    metrics = {
        'accuracy': float(accuracy_score(y_test, y_pred)),
        'balanced_accuracy': float(balanced_accuracy_score(y_test, y_pred)),
        'f1_macro': float(
            f1_score(y_test, y_pred, average='macro', zero_division=0)
        ),
        'mcc': float(matthews_corrcoef(y_test, y_pred)),
    }
    conf = confusion_matrix(y_test, y_pred, labels=sorted_classes).tolist()
    return metrics, conf


def evaluate(
    classes: dict[str, str],
    reference: str,
    config: dict,
    folds: int = 5,
    seed: int = 0,
    preset: str = 'virus',
) -> EvalResult:
    """Run stratified group k-fold cross-validation without k-mer leakage."""
    if not classes:
        raise ValueError('at least one class is required')
    sorted_classes = sorted(classes)
    sample_ids, labels, groups = _collect_samples(classes, sorted_classes)
    label_of = dict(zip(sample_ids, labels))
    config_json = json.dumps(config)

    splitter = StratifiedGroupKFold(
        n_splits=folds, shuffle=True, random_state=seed
    )
    fold_results: list[FoldResult] = []
    for fold, (train_idx, test_idx) in enumerate(
        splitter.split(sample_ids, labels, groups)
    ):
        train_ids = sorted(sample_ids[i] for i in train_idx)
        test_ids = sorted(sample_ids[i] for i in test_idx)
        train_by_class: dict[str, list[str]] = {c: [] for c in sorted_classes}
        for sid in train_ids:
            train_by_class[label_of[sid]].append(sid)

        features = _select_features(
            classes,
            sorted_classes,
            reference,
            config_json,
            preset,
            train_by_class,
            fold,
        )
        matrix, row_of = _feature_matrix(
            classes, sorted_classes, features, config, sample_ids
        )
        x_train = matrix[[row_of[sid] for sid in train_ids]]
        x_test = matrix[[row_of[sid] for sid in test_ids]]
        y_train = [label_of[sid] for sid in train_ids]
        y_test = [label_of[sid] for sid in test_ids]

        clf = RandomForestClassifier(n_estimators=100, random_state=seed)
        clf.fit(x_train, y_train)
        y_pred = clf.predict(x_test)
        metrics, conf = _score_fold(y_test, y_pred, sorted_classes)
        fold_results.append(
            FoldResult(
                fold=fold,
                train_ids=train_ids,
                test_ids=test_ids,
                n_features=len(features),
                metrics=metrics,
                confusion=conf,
            )
        )

    mean = {
        m: float(np.mean([f.metrics[m] for f in fold_results]))
        for m in METRICS
    }
    std = {
        m: float(np.std([f.metrics[m] for f in fold_results], ddof=0))
        for m in METRICS
    }
    return EvalResult(
        classes=sorted_classes, folds=fold_results, mean=mean, std=std
    )
