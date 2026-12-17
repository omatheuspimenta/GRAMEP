import csv
import importlib.util
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _load_tool(name: str):
    path = ROOT / 'tools' / f'{name}.py'
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


make_fixtures = _load_tool('make_fixtures')
compare_callers = _load_tool('compare_callers')


def _read_truth(path: Path) -> set[tuple[int, str, str]]:
    truth: set[tuple[int, str, str]] = set()
    with path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            truth.add((int(row['pos']), row['ref'], row['alt']))
    return truth


def test_new_caller_not_worse_on_simulated_data(tmp_path: Path) -> None:
    exe = compare_callers.v1_executable()
    if exe is None:
        pytest.skip('GRAMEP_V1 is not set (path to a GRAMEP 1.3.0 executable)')
    compare_callers.check_v1(exe)

    leg_tp = 0
    leg_rep = 0
    new_tp = 0
    new_rep = 0
    total_truth = 0

    for seed in (1, 2, 3):
        sim_dir = tmp_path / f'seed_{seed}'
        make_fixtures.simulate(sim_dir, seed=seed)
        ref = sim_dir / 'reference.fasta'
        seq = sim_dir / 'variant.fasta'
        truth = _read_truth(sim_dir / 'truth.tsv')

        leg = compare_callers.legacy_calls(
            exe, ref, seq, sim_dir / 'legacy', k=10
        )
        new_rows, _, _ = compare_callers.new_calls(
            ref, seq, sim_dir / 'new', k=10
        )
        new_snps = {
            (r['pos'], r['ref'], r['alt'])
            for r in new_rows
            if r['type'] == 'SNP'
        }

        leg_tp += len(leg & truth)
        leg_rep += len(leg)
        new_tp += len(new_snps & truth)
        new_rep += len(new_snps)
        total_truth += len(truth)

    legacy_precision = 1.0 if leg_rep == 0 else leg_tp / leg_rep
    legacy_recall = 1.0 if total_truth == 0 else leg_tp / total_truth
    new_precision = 1.0 if new_rep == 0 else new_tp / new_rep
    new_recall = 1.0 if total_truth == 0 else new_tp / total_truth

    assert new_rep > 0
    assert new_precision >= legacy_precision
    assert new_recall >= legacy_recall


def test_score_edge_cases() -> None:
    x = (1, 'A', 'C')
    y = (2, 'G', 'T')
    assert compare_callers.score(set(), {x}) == (1.0, 0.0)
    assert compare_callers.score({x}, set()) == (0.0, 1.0)
    assert compare_callers.score({x, y}, {x}) == (0.5, 1.0)


def test_reason_rules() -> None:
    reference_seq = 'A' * 30 + 'C' + 'G' * 30
    call = (31, 'C', 'T')

    del_row = {'pos': 28, 'ref': 'AAAC', 'alt': 'A', 'type': 'DEL'}
    assert (
        compare_callers.reason(call, [del_row], reference_seq, [], 5, 10)
        == 'part of the deletion 28 AAAC>A reported by the new caller'
    )

    snp_row = {'pos': 35, 'ref': 'G', 'alt': 'T', 'type': 'SNP'}
    assert (
        compare_callers.reason(call, [snp_row], reference_seq, [], 5, 10)
        == 'the new caller reports 35 G>T at this site'
    )

    samples = ['A' * 30 + 'T' + 'G' * 30] * 3
    assert (
        compare_callers.reason(call, [], reference_seq, samples, 5, 10)
        == 'alternative context in 3 of 3 samples, below the threshold 5'
    )


def _write_fake(path: Path, body: str) -> Path:
    path.write_text(f'#!{sys.executable}\n{body}', encoding='utf-8')
    os.chmod(path, 0o755)
    return path


def test_legacy_calls_parses_variations(tmp_path: Path) -> None:
    body = '\n'.join(
        [
            'import sys',
            'from pathlib import Path',
            'args = sys.argv[1:]',
            "save = Path(args[args.index('--save-path') + 1])",
            "stem = Path(args[args.index('--spath') + 1]).stem",
            'out = save / stem',
            'out.mkdir(parents=True, exist_ok=True)',
            "txt = out / f'{stem}_variations.txt'",
            "txt.write_text(str(['3050:AC', '3100:CG']), encoding='utf-8')",
        ]
    )
    fake = _write_fake(tmp_path / 'fake_gramep', body)
    res = compare_callers.legacy_calls(
        str(fake),
        tmp_path / 'ref.fasta',
        tmp_path / 'sample.fasta',
        tmp_path / 'work',
    )
    assert res == {(3050, 'A', 'C'), (3100, 'C', 'G')}


def test_legacy_calls_exit_1_without_file(tmp_path: Path) -> None:
    fake = _write_fake(tmp_path / 'fake_gramep', 'import sys\nsys.exit(1)\n')
    res = compare_callers.legacy_calls(
        str(fake),
        tmp_path / 'ref.fasta',
        tmp_path / 'sample.fasta',
        tmp_path / 'work',
    )
    assert res == set()


def test_legacy_calls_other_failure_raises(tmp_path: Path) -> None:
    fake = _write_fake(
        tmp_path / 'fake_gramep',
        "import sys\nsys.stderr.write('boom\\n')\nsys.exit(3)\n",
    )
    with pytest.raises(RuntimeError) as exc_info:
        compare_callers.legacy_calls(
            str(fake),
            tmp_path / 'ref.fasta',
            tmp_path / 'sample.fasta',
            tmp_path / 'work',
        )
    msg = str(exc_info.value)
    assert 'exit 3' in msg
    assert 'boom' in msg


def test_check_v1(tmp_path: Path) -> None:
    good = _write_fake(tmp_path / 'good', "print('GRAMEP version: 1.3.0')\n")
    compare_callers.check_v1(str(good))

    bad = _write_fake(tmp_path / 'bad', "print('GRAMEP version: 1.2.0')\n")
    with pytest.raises(RuntimeError):
        compare_callers.check_v1(str(bad))

    with pytest.raises(RuntimeError, match='cannot run'):
        compare_callers.check_v1(str(tmp_path / 'missing'))


def test_v1_executable_env(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv('GRAMEP_V1', raising=False)
    assert compare_callers.v1_executable() is None

    monkeypatch.setenv('GRAMEP_V1', '')
    assert compare_callers.v1_executable() is None

    monkeypatch.setenv('GRAMEP_V1', '/x/gramep')
    assert compare_callers.v1_executable() == '/x/gramep'
