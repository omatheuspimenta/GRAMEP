import csv
import shutil
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()
SYN_DIR = Path('tests/data/syn_classes')
REF = str(SYN_DIR / 'reference.fasta')


def _copy_classes(
    tmp_path: Path, names: tuple[str, ...] = ('X.fasta', 'Y.fasta')
) -> Path:
    classes_dir = tmp_path / 'classes'
    classes_dir.mkdir(exist_ok=True)
    for name in names:
        shutil.copy(SYN_DIR / name, classes_dir / name)
    return classes_dir


def _run_classify(
    classes_dir: Path, out: Path, extra: list[str] | None = None
):
    args = [
        'classify',
        '--dir-path',
        str(classes_dir),
        '--reference-path',
        REF,
        '--save-path',
        str(out),
        '-w',
        '15',
    ]
    if extra:
        args.extend(extra)
    return runner.invoke(app, args)


def test_classify_writes_model(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    result = _run_classify(classes_dir, out)
    assert result.exit_code == 0, result.output
    for name in ('kmers.txt', 'model.skops', 'metadata.json'):
        assert (out / 'model' / name).is_file()
    assert (out / 'evaluation.tsv').is_file()
    assert 'Summary' in result.output
    assert 'Classes      X, Y' in result.output
    assert 'Samples      40' in result.output
    assert any(
        line.startswith('  mcc') and 'mean ' in line
        for line in result.output.splitlines()
    )


def test_classify_refuses_existing(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    first = _run_classify(classes_dir, out)
    assert first.exit_code == 0, first.output

    second = _run_classify(classes_dir, out)
    assert second.exit_code == 2
    assert 'output already exists' in second.output

    forced = _run_classify(classes_dir, out, ['--force'])
    assert forced.exit_code == 0, forced.output


def test_classify_evaluate_none(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    result = _run_classify(classes_dir, out, ['--evaluate', 'none'])
    assert result.exit_code == 0, result.output
    assert not (out / 'evaluation.tsv').exists()
    assert not any(
        line.startswith('  mcc') for line in result.output.splitlines()
    )


def test_classify_one_class_is_error(tmp_path):
    classes_dir = _copy_classes(tmp_path, ('X.fasta',))
    out = tmp_path / 'out'
    result = _run_classify(classes_dir, out)
    assert result.exit_code == 2
    assert 'at least two class files' in result.output


def test_classify_removed_options(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    with_step = _run_classify(classes_dir, out, ['-s', '1'])
    assert with_step.exit_code == 2

    with_get_kmers = _run_classify(classes_dir, out, ['--get-kmers'])
    assert with_get_kmers.exit_code == 2


def test_predict(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    train_res = _run_classify(classes_dir, out, ['--evaluate', 'none'])
    assert train_res.exit_code == 0, train_res.output

    pred = tmp_path / 'pred'
    result = runner.invoke(
        app,
        [
            'predict',
            '--model',
            str(out / 'model'),
            '--predict-seq-path',
            str(SYN_DIR / 'Y.fasta'),
            '--save-path',
            str(pred),
        ],
    )
    assert result.exit_code == 0, result.output

    tsv_path = pred / 'predictions.tsv'
    assert tsv_path.is_file()
    with tsv_path.open(encoding='utf-8', newline='') as f:
        rows = list(csv.reader(f, delimiter='\t'))
    assert rows[0] == [
        'sample',
        'predicted_class',
        'probability',
        'confidence',
    ]
    assert len(rows[1:]) == 20
    assert all(row[1] == 'Y' for row in rows[1:])
    assert (
        'Warning: 20 of 20 predicted samples were seen in training'
        in result.output
    )
    assert 'Samples      20' in result.output
    assert 'ssigned' not in result.output


def test_predict_refuses_existing(tmp_path):
    classes_dir = _copy_classes(tmp_path)
    out = tmp_path / 'out'
    train_res = _run_classify(classes_dir, out, ['--evaluate', 'none'])
    assert train_res.exit_code == 0, train_res.output

    pred = tmp_path / 'pred'
    args = [
        'predict',
        '--model',
        str(out / 'model'),
        '--predict-seq-path',
        str(SYN_DIR / 'Y.fasta'),
        '--save-path',
        str(pred),
    ]
    first = runner.invoke(app, args)
    assert first.exit_code == 0, first.output

    second = runner.invoke(app, args)
    assert second.exit_code == 2

    forced = runner.invoke(app, [*args, '--force'])
    assert forced.exit_code == 0, forced.output


def test_predict_bad_model_dir(tmp_path):
    empty_model = tmp_path / 'empty_model'
    empty_model.mkdir()
    result = runner.invoke(
        app,
        [
            'predict',
            '--model',
            str(empty_model),
            '--predict-seq-path',
            str(SYN_DIR / 'Y.fasta'),
            '--save-path',
            str(tmp_path / 'pred'),
        ],
    )
    assert result.exit_code == 2
    assert 'is not a GRAMEP model directory' in result.output
