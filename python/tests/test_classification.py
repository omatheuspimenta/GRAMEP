import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
import skops.io
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import FunctionTransformer

from gramep.classification import (
    _top_class,
    discover_classes,
    predict,
    prediction_warnings,
    train,
)
from gramep.config import run_config
from gramep.features import count_matrix
from gramep.model_io import MODEL_FORMAT, read_model_dir, write_model_dir

REF = 'tests/data/syn_classes/reference.fasta'
X = 'tests/data/syn_classes/X.fasta'
Y = 'tests/data/syn_classes/Y.fasta'
CONFIG = run_config('virus', 15, 1, None, None, None)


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


@pytest.fixture(scope='module')
def trained(tmp_path_factory):
    save_dir = tmp_path_factory.mktemp('trained')
    return train(
        {'X': X, 'Y': Y},
        REF,
        CONFIG,
        str(save_dir),
        evaluate_mode='cv',
        folds=5,
        seed=0,
    )


def test_model_dir_files(trained):
    save_dir = trained.model_dir.parent
    assert (save_dir / 'model' / 'kmers.txt').is_file()
    assert (save_dir / 'model' / 'model.skops').is_file()
    assert (save_dir / 'model' / 'metadata.json').is_file()
    for pattern in ('*.sav', '*.pkl', '*.joblib'):
        assert list(save_dir.rglob(pattern)) == []


def test_metadata_contents(trained):
    meta = json.loads(
        (trained.model_dir / 'metadata.json').read_text(encoding='utf-8')
    )
    kmers = (
        (trained.model_dir / 'kmers.txt')
        .read_text(encoding='utf-8')
        .splitlines()
    )
    assert meta['format'] == 'gramep-model/1'
    assert meta['k'] == 15
    assert meta['strand'] == 'stranded'
    assert meta['classes'] == ['X', 'Y']
    assert meta['n_features'] == len(kmers)
    assert meta['n_features'] > 0
    assert len(meta['training_samples']) == 40
    for sample in meta['training_samples']:
        assert re.fullmatch(r'[0-9a-f]{40}', sample['sha1'])
    assert meta['config'] == CONFIG
    assert meta['evaluation']['folds'] == 5
    assert len(meta['evaluation']['per_fold']) == 5
    total = sum(sum(row) for row in meta['evaluation']['confusion'])
    assert total == 40
    assert meta['evaluation']['mean']['mcc'] >= 0.9


def test_kmers_sorted_and_length_k(trained):
    kmers = (
        (trained.model_dir / 'kmers.txt')
        .read_text(encoding='utf-8')
        .splitlines()
    )
    assert kmers == sorted(set(kmers))
    assert all(len(kmer) == 15 for kmer in kmers)


def test_evaluation_tsv(trained):
    eval_path = trained.model_dir.parent / 'evaluation.tsv'
    lines = eval_path.read_text(encoding='utf-8').splitlines()
    expected_header = (
        'fold\tn_train\tn_test\tn_features\t'
        'accuracy\tbalanced_accuracy\tf1_macro\tmcc'
    )
    assert lines[0] == expected_header
    assert len(lines) == 8
    for idx, line in enumerate(lines[1:6], start=1):
        fields = line.split('\t')
        assert fields[0] == str(idx)
        for val in fields[4:]:
            assert re.fullmatch(r'-?\d+\.\d{6}', val)
    for label, line in zip(('mean', 'std'), lines[6:]):
        fields = line.split('\t')
        assert fields[0] == label
        assert fields[1:4] == ['', '', '']
        for val in fields[4:]:
            assert re.fullmatch(r'-?\d+\.\d{6}', val)


def test_evaluate_none_removes_stale_table(tmp_path):
    stale = tmp_path / 'evaluation.tsv'
    stale.write_text('stale\n', encoding='utf-8')
    res = train(
        {'X': X, 'Y': Y}, REF, CONFIG, str(tmp_path), evaluate_mode='none'
    )
    assert not stale.exists()
    meta = json.loads(
        (res.model_dir / 'metadata.json').read_text(encoding='utf-8')
    )
    assert meta['evaluation'] is None


def test_round_trip_predicts_training_classes(trained, tmp_path):
    res_x = predict(str(trained.model_dir), X, str(tmp_path / 'x'))
    lines = res_x.output.read_text(encoding='utf-8').splitlines()
    assert lines[0] == 'sample\tpredicted_class\tprobability\tconfidence'
    assert len(lines) == 21
    for line in lines[1:]:
        _, pred_cls, prob, conf = line.split('\t')
        assert pred_cls == 'X'
        assert re.fullmatch(r'\d+\.\d{6}', prob)
        assert re.fullmatch(r'\d+\.\d{6}', conf)
    assert res_x.n_seen_in_training == 20
    warnings = prediction_warnings(res_x)
    assert len(warnings) == 1
    assert warnings[0].startswith(
        '20 of 20 predicted samples were seen in training'
    )

    res_y = predict(str(trained.model_dir), Y, str(tmp_path / 'y'))
    assert len(res_y.predictions) == 20
    assert all(p.predicted_class == 'Y' for p in res_y.predictions)


def test_unseen_sample_no_warning(trained, tmp_path):
    rec_id, seq = _read_fasta(X)[0]
    alt = 'C' if seq[0] != 'C' else 'G'
    unseen = _write_fasta(tmp_path / 'unseen.fasta', [(rec_id, alt + seq[1:])])
    res = predict(str(trained.model_dir), unseen, str(tmp_path / 'out'))
    assert res.n_seen_in_training == 0
    assert prediction_warnings(res) == []


def test_most_probable_class_is_always_reported(
    trained, tmp_path, monkeypatch
):
    monkeypatch.setattr(
        RandomForestClassifier,
        'predict_proba',
        lambda _self, x: np.tile([0.49, 0.51], (x.shape[0], 1)),
    )
    res_high = predict(str(trained.model_dir), X, str(tmp_path / 'high'))
    assert all(p.predicted_class == 'Y' for p in res_high.predictions)
    assert all(
        p.probability == pytest.approx(0.51) for p in res_high.predictions
    )
    assert all(
        p.confidence == pytest.approx(0.02) for p in res_high.predictions
    )
    rows = res_high.output.read_text(encoding='utf-8').splitlines()[1:]
    assert all(row.endswith('\tY\t0.510000\t0.020000') for row in rows)

    monkeypatch.setattr(
        RandomForestClassifier,
        'predict_proba',
        lambda _self, x: np.tile([0.45, 0.40], (x.shape[0], 1)),
    )
    res_low = predict(str(trained.model_dir), X, str(tmp_path / 'low'))
    assert all(p.predicted_class == 'X' for p in res_low.predictions)
    assert all(
        p.probability == pytest.approx(0.45) for p in res_low.predictions
    )
    assert all(
        p.confidence == pytest.approx(0.05) for p in res_low.predictions
    )

    monkeypatch.setattr(
        RandomForestClassifier,
        'predict_proba',
        lambda _self, x: np.tile([0.5, 0.5], (x.shape[0], 1)),
    )
    res_tie = predict(str(trained.model_dir), X, str(tmp_path / 'tie'))
    assert all(p.predicted_class == 'X' for p in res_tie.predictions)
    assert all(p.confidence == 0.0 for p in res_tie.predictions)


@pytest.mark.parametrize(
    ('row', 'expected'),
    [
        ([0.2, 0.5, 0.3], (1, 0.5, 0.2)),
        ([0.4, 0.2, 0.4], (0, 0.4, 0.0)),
        ([1.0, 0.0], (0, 1.0, 1.0)),
        ([1.0], (0, 1.0, 1.0)),
    ],
)
def test_top_class(row, expected):
    index, probability, margin = _top_class(np.array(row))
    exp_index, exp_probability, exp_margin = expected
    assert index == exp_index
    assert probability == pytest.approx(exp_probability)
    assert margin == pytest.approx(exp_margin)


def test_inconsistent_k_is_error(trained, tmp_path):
    copy_dir = tmp_path / 'model'
    shutil.copytree(trained.model_dir, copy_dir)
    meta_path = copy_dir / 'metadata.json'
    meta = json.loads(meta_path.read_text(encoding='utf-8'))
    meta['k'] = 13
    meta_path.write_text(json.dumps(meta), encoding='utf-8')
    with pytest.raises(ValueError, match='inconsistent'):
        predict(str(copy_dir), X, str(tmp_path / 'out'))


def test_missing_file_is_error(trained, tmp_path):
    copy_dir = tmp_path / 'model'
    shutil.copytree(trained.model_dir, copy_dir)
    (copy_dir / 'model.skops').unlink()
    with pytest.raises(ValueError, match='is not a GRAMEP model directory'):
        predict(str(copy_dir), X, str(tmp_path / 'out'))


def _double(x):
    return x * 2


def test_untrusted_type_is_refused(tmp_path):
    est = FunctionTransformer(func=_double)
    model_dir = tmp_path / 'model'
    kmers = ['A' * 15]
    meta = {'format': MODEL_FORMAT, 'k': 15, 'n_features': 1}
    write_model_dir(model_dir, est, kmers, meta)
    found = skops.io.get_untrusted_types(file=model_dir / 'model.skops')
    assert set(found) - {'sklearn.tree._tree.Tree'}
    with pytest.raises(
        ValueError, match='contains types GRAMEP does not load'
    ):
        read_model_dir(model_dir)


def test_discover_classes(tmp_path):
    two_dir = tmp_path / 'two'
    two_dir.mkdir()
    a_fa = _write_fasta(two_dir / 'A.fasta', [('a', 'ACGT')])
    b_fa = _write_fasta(two_dir / 'B.fa', [('b', 'ACGT')])
    assert discover_classes(str(two_dir)) == {'A': a_fa, 'B': b_fa}

    one_dir = tmp_path / 'one'
    one_dir.mkdir()
    _write_fasta(one_dir / 'A.fasta', [('a', 'ACGT')])
    with pytest.raises(ValueError, match='at least two class files'):
        discover_classes(str(one_dir))

    dup_dir = tmp_path / 'dup'
    dup_dir.mkdir()
    _write_fasta(dup_dir / 'A.fasta', [('a', 'ACGT')])
    _write_fasta(dup_dir / 'A.fa', [('b', 'ACGT')])
    with pytest.raises(ValueError, match='two files give class'):
        discover_classes(str(dup_dir))


def test_too_few_samples(tmp_path):
    y_one = _write_fasta(tmp_path / 'Y.fasta', _read_fasta(Y)[:1])
    with pytest.raises(ValueError, match='has too few samples'):
        train(
            {'X': X, 'Y': y_one},
            REF,
            CONFIG,
            str(tmp_path / 'out'),
            evaluate_mode='none',
        )


def test_auto_k_refused(tmp_path):
    auto_cfg = run_config('virus', 'auto', 1, None, None, None)
    with pytest.raises(ValueError, match='fixed k'):
        train(
            {'X': X, 'Y': Y},
            REF,
            auto_cfg,
            str(tmp_path / 'out'),
            evaluate_mode='none',
        )


def test_seed_reproducible(tmp_path):
    r1 = train(
        {'X': X, 'Y': Y},
        REF,
        CONFIG,
        str(tmp_path / 'r1'),
        evaluate_mode='none',
        seed=3,
    )
    r2 = train(
        {'X': X, 'Y': Y},
        REF,
        CONFIG,
        str(tmp_path / 'r2'),
        evaluate_mode='none',
        seed=3,
    )
    k1 = (r1.model_dir / 'kmers.txt').read_text(encoding='utf-8')
    k2 = (r2.model_dir / 'kmers.txt').read_text(encoding='utf-8')
    assert k1 == k2
    b1 = read_model_dir(r1.model_dir)
    b2 = read_model_dir(r2.model_dir)
    fm = count_matrix(('file', X), b1.kmers, CONFIG)
    assert np.array_equal(
        b1.classifier.predict_proba(fm.matrix),
        b2.classifier.predict_proba(fm.matrix),
    )


def test_no_pickle_in_new_modules():
    pkg_dir = Path(__file__).resolve().parents[1] / 'gramep'
    forbidden = ('pickle', 'joblib', 'MinMaxScaler', 'train_test_split')
    for name in ('model_io.py', 'classification.py'):
        text = (pkg_dir / name).read_text(encoding='utf-8')
        for token in forbidden:
            assert token not in text
