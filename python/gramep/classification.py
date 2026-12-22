"""Train and predict k-mer Random Forest classifiers."""

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import sklearn
import skops
from sklearn.ensemble import RandomForestClassifier

import gramep
from gramep.evaluate import (
    METRICS,
    EvalResult,
    _collect_samples,
    _feature_matrix,
    _read_fasta,
    _select_features,
    evaluate,
)
from gramep.features import count_matrix
from gramep.model_io import MODEL_FORMAT, read_model_dir, write_model_dir
from gramep.naming import class_name, discover_sequence_files

EVALUATION_FILE = 'evaluation.tsv'
PREDICTIONS_FILE = 'predictions.tsv'
MODEL_DIR = 'model'
N_ESTIMATORS = 100


@dataclass(frozen=True)
class TrainResult:
    """Outcome of training a GRAMEP classifier."""

    model_dir: Path
    classes: list[str]
    n_samples: int
    n_features: int
    evaluation: EvalResult | None


@dataclass(frozen=True)
class Prediction:
    """Predicted class, probability and confidence for a single sample."""

    sample: str
    predicted_class: str
    probability: float
    confidence: float


@dataclass(frozen=True)
class PredictResult:
    """Outcome of predicting classes for a sequence file."""

    predictions: list[Prediction]
    n_records: int
    n_seen_in_training: int
    output: Path


def discover_classes(dir_path: str) -> dict[str, str]:
    """Map class names to sequence files directly inside `dir_path`."""
    classes: dict[str, str] = {}
    for path in discover_sequence_files(dir_path):
        name = class_name(path)
        if name in classes:
            first = classes[name]
            raise ValueError(
                f'two files give class {name!r}: {first} and {path}'
            )
        classes[name] = path
    if len(classes) < 2:
        raise ValueError(
            f'classify needs at least two class files in {dir_path}; '
            f'found {len(classes)}'
        )
    return classes


def _fixed_k(config: dict) -> int:
    k_cfg = config.get('k')
    if (
        not isinstance(k_cfg, dict)
        or not isinstance(k_cfg.get('fixed'), int)
        or isinstance(k_cfg.get('fixed'), bool)
    ):
        raise ValueError('classify needs a fixed k (an integer --word)')
    return k_cfg['fixed']


def _sum_confusion(evaluation: EvalResult) -> list[list[int]]:
    total = np.sum(
        [np.array(f.confusion, dtype=int) for f in evaluation.folds], axis=0
    )
    return total.tolist()


def _evaluation_metadata(
    evaluation: EvalResult | None, folds: int, seed: int
) -> dict | None:
    if evaluation is None:
        return None
    return {
        'method': 'cv',
        'folds': folds,
        'seed': seed,
        'mean': evaluation.mean,
        'std': evaluation.std,
        'per_fold': [
            {
                'fold': f.fold + 1,
                'n_train': len(f.train_ids),
                'n_test': len(f.test_ids),
                'n_features': f.n_features,
                'metrics': f.metrics,
            }
            for f in evaluation.folds
        ],
        'confusion': _sum_confusion(evaluation),
    }


def _write_evaluation_tsv(path: Path, evaluation: EvalResult) -> None:
    header = ['fold', 'n_train', 'n_test', 'n_features', *METRICS]
    lines = ['\t'.join(header)]
    for f in evaluation.folds:
        row = [
            str(f.fold + 1),
            str(len(f.train_ids)),
            str(len(f.test_ids)),
            str(f.n_features),
            *(f'{f.metrics[m]:.6f}' for m in METRICS),
        ]
        lines.append('\t'.join(row))
    for label, stats in (('mean', evaluation.mean), ('std', evaluation.std)):
        row = [label, '', '', '', *(f'{stats[m]:.6f}' for m in METRICS)]
        lines.append('\t'.join(row))
    with path.open('w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def train(
    classes: dict[str, str],
    reference: str,
    config: dict,
    save_path: str,
    evaluate_mode: str = 'cv',
    folds: int = 5,
    seed: int = 0,
) -> TrainResult:
    """Train a Random Forest classifier on exclusive k-mers and save it."""
    if evaluate_mode not in ('cv', 'none'):
        raise ValueError(
            f"unknown evaluation mode {evaluate_mode!r}; use 'cv' or 'none'"
        )
    k = _fixed_k(config)

    sorted_classes = sorted(classes)
    sample_ids, labels, groups = _collect_samples(classes, sorted_classes)

    train_by_class: dict[str, list[str]] = {c: [] for c in sorted_classes}
    for sid, label in zip(sample_ids, labels):
        train_by_class[label].append(sid)
    for cls in sorted_classes:
        n = len(train_by_class[cls])
        if n < 2:
            raise ValueError(
                f'class {cls!r} has too few samples ({n}); '
                'at least 2 are needed'
            )

    if evaluate_mode == 'cv':
        evaluation = evaluate(
            classes, reference, config, folds=folds, seed=seed, preset='virus'
        )
    else:
        evaluation = None

    features = _select_features(
        classes,
        sorted_classes,
        reference,
        json.dumps(config),
        'virus',
        train_by_class,
        0,
    )
    if not features:
        raise ValueError(
            'no exclusive k-mers were selected from the training samples; '
            'nothing to train on'
        )

    matrix, row_of = _feature_matrix(
        classes, sorted_classes, features, config, sample_ids
    )
    x = matrix[[row_of[s] for s in sample_ids]]
    classifier = RandomForestClassifier(
        n_estimators=N_ESTIMATORS, random_state=seed
    )
    classifier.fit(x, labels)

    metadata = {
        'format': MODEL_FORMAT,
        'gramep_version': gramep.__version__,
        'sklearn_version': sklearn.__version__,
        'skops_version': skops.__version__,
        'k': k,
        'strand': config['strand'],
        'config': config,
        'classes': sorted_classes,
        'n_features': len(features),
        'n_estimators': N_ESTIMATORS,
        'seed': seed,
        'training_samples': [
            {'id': sid, 'class': label, 'sha1': digest}
            for sid, label, digest in zip(sample_ids, labels, groups)
        ],
        'evaluation': _evaluation_metadata(evaluation, folds, seed),
    }

    model_dir = Path(save_path) / MODEL_DIR
    write_model_dir(model_dir, classifier, features, metadata)

    eval_path = Path(save_path) / EVALUATION_FILE
    if evaluation is None:
        eval_path.unlink(missing_ok=True)
    else:
        _write_evaluation_tsv(eval_path, evaluation)

    return TrainResult(
        model_dir, sorted_classes, len(sample_ids), len(features), evaluation
    )


def _top_class(row: np.ndarray) -> tuple[int, float, float]:
    """Return the index, probability and margin of the most probable class.

    The margin is the highest probability minus the second highest one (the
    highest itself when there is a single class). Ties go to the first class.
    """
    index = int(np.argmax(row))
    probability = float(row[index])
    others = np.delete(row, index)
    if others.size == 0:
        margin = probability
    else:
        margin = probability - float(others.max())
    return index, probability, margin


def predict(
    model_dir: str, predict_seq_path: str, save_path: str
) -> PredictResult:
    """Predict classes for sequences in `predict_seq_path` from `model_dir`."""
    bundle = read_model_dir(Path(model_dir))
    records = _read_fasta(predict_seq_path)
    if not records:
        raise ValueError(f'input file {predict_seq_path} is empty')

    fm = count_matrix(
        ('file', predict_seq_path), bundle.kmers, bundle.metadata['config']
    )
    proba = bundle.classifier.predict_proba(fm.matrix)
    class_labels = [str(c) for c in bundle.classifier.classes_]

    predictions: list[Prediction] = []
    for i, sid in enumerate(fm.sample_ids):
        index, probability, confidence = _top_class(proba[i])
        predictions.append(
            Prediction(sid, class_labels[index], probability, confidence)
        )

    training = {s['sha1'] for s in bundle.metadata['training_samples']}
    digest_of = {
        rid: hashlib.sha1(seq.encode('utf-8')).hexdigest()
        for rid, seq in records
    }
    n_seen = sum(1 for sid in fm.sample_ids if digest_of.get(sid) in training)

    out_dir = Path(save_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    output_path = out_dir / PREDICTIONS_FILE
    lines = ['sample\tpredicted_class\tprobability\tconfidence']
    for pred in predictions:
        lines.append(
            f'{pred.sample}\t{pred.predicted_class}\t'
            f'{pred.probability:.6f}\t{pred.confidence:.6f}'
        )
    with output_path.open('w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')

    return PredictResult(predictions, len(records), n_seen, output_path)


def prediction_warnings(result: PredictResult) -> list[str]:
    """Return user-facing warning lines for a `PredictResult`."""
    warnings: list[str] = []
    if result.n_seen_in_training > 0:
        n_pred = len(result.predictions)
        warnings.append(
            f'{result.n_seen_in_training} of {n_pred} predicted samples '
            'were seen in training; their predictions are not an '
            'independent test'
        )
    if len(result.predictions) < result.n_records:
        dropped = result.n_records - len(result.predictions)
        warnings.append(
            f'{dropped} of {result.n_records} records were dropped '
            'and have no prediction'
        )
    return warnings
