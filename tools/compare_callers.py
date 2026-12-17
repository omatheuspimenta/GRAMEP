import argparse
import ast
import csv
import importlib.util
import json
import os
import subprocess
import tempfile
from pathlib import Path

from gramep.config import run_config
from gramep.mutations import call_mutations_v2

V1_ENV = 'GRAMEP_V1'
V1_VERSION_LINE = 'GRAMEP version: 1.3.0'

ROOT = Path(__file__).resolve().parents[1]
VOC_REF = ROOT / 'data' / 'reference' / 'SARS-CoV2_wuhan_refseq.fasta'
VOC_DIR = ROOT / 'data' / 'VOCs'
VOC_CLASSES = ['Alpha', 'Beta', 'Delta', 'Gamma', 'Omicron']


def _load_make_fixtures():
    path = Path(__file__).resolve().with_name('make_fixtures.py')
    spec = importlib.util.spec_from_file_location('make_fixtures', path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_fasta(path: Path) -> list[str]:
    sequences: list[str] = []
    chunks: list[str] | None = None
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('>'):
            if chunks is not None:
                sequences.append(''.join(chunks))
            chunks = []
        elif line and chunks is not None:
            chunks.append(line.strip())
    if chunks is not None:
        sequences.append(''.join(chunks))
    return sequences


def _read_truth(path: Path) -> set[tuple[int, str, str]]:
    truth: set[tuple[int, str, str]] = set()
    with path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            truth.add((int(row['pos']), row['ref'], row['alt']))
    return truth


def v1_executable() -> str | None:
    """Path of the GRAMEP 1.3.0 executable named by $GRAMEP_V1, or None."""
    return os.environ.get(V1_ENV) or None


def check_v1(executable: str) -> None:
    """Raise RuntimeError unless `executable --version` is GRAMEP 1.3.0."""
    try:
        res = subprocess.run(
            [executable, '--version'], capture_output=True, text=True
        )
    except OSError as exc:
        raise RuntimeError(f'cannot run {executable}: {exc}') from exc
    lines = [line.strip() for line in res.stdout.splitlines()]
    if res.returncode != 0 or V1_VERSION_LINE not in lines:
        raise RuntimeError(
            f'{executable} is not GRAMEP 1.3.0 '
            f'(--version printed {res.stdout.strip()!r})'
        )


def legacy_calls(
    executable: str,
    reference: Path,
    sequence: Path,
    workdir: Path,
    k: int = 10,
) -> set[tuple[int, str, str]]:
    cmd = [
        executable,
        'get-mutations',
        '--rpath',
        str(reference),
        '--spath',
        str(sequence),
        '--save-path',
        str(workdir),
        '--word',
        str(k),
        '--step',
        '1',
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode not in (0, 1):
        raise RuntimeError(
            f'GRAMEP 1.3.0 failed on {sequence} '
            f'(exit {res.returncode}): {res.stderr.strip()}'
        )

    var_path = workdir / sequence.stem / f'{sequence.stem}_variations.txt'
    if not var_path.exists():
        return set()

    items = ast.literal_eval(var_path.read_text(encoding='utf-8'))
    calls: set[tuple[int, str, str]] = set()
    for item in items:
        pos_str, change = item.split(':', 1)
        calls.add((int(pos_str), change[0], change[1]))
    return calls


def new_calls(
    reference: Path,
    sequence: Path,
    workdir: Path,
    k: int = 10,
) -> tuple[list[dict], int, int]:
    config = run_config('virus', k, 1, None, None, None)
    summary = call_mutations_v2(
        reference_path=str(reference),
        sequence_path=str(sequence),
        save_path=str(workdir),
        preset='virus',
        config=config,
    )
    class_dir = workdir / sequence.stem
    rows: list[dict] = []
    with (class_dir / 'mutations.tsv').open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            row['pos'] = int(row['pos'])
            rows.append(row)

    run_data = json.loads((class_dir / 'run.json').read_text(encoding='utf-8'))
    threshold = int(run_data['counts']['threshold'])
    return rows, threshold, int(summary['n_samples'])


def score(reported: set, truth: set) -> tuple[float, float]:
    tp = len(reported & truth)
    precision = 1.0 if not reported else tp / len(reported)
    recall = 1.0 if not truth else tp / len(truth)
    return precision, recall


def reason(
    call: tuple[int, str, str],
    new_rows: list[dict],
    reference_seq: str,
    samples: list[str],
    threshold: int,
    k: int,
) -> str:
    p, _, alt = call
    for row in new_rows:
        if row['type'] in ('INS', 'DEL'):
            row_pos = row['pos']
            if row_pos - k <= p <= row_pos + len(row['ref']) - 1 + k:
                kind = 'deletion' if row['type'] == 'DEL' else 'insertion'
                return (
                    f'part of the {kind} {row_pos} '
                    f'{row["ref"]}>{row["alt"]} reported by the new caller'
                )

    nearby = [row for row in new_rows if abs(row['pos'] - p) <= k]
    if nearby:
        nearest = min(nearby, key=lambda r: (abs(r['pos'] - p), r['pos']))
        return (
            f'the new caller reports {nearest["pos"]} '
            f'{nearest["ref"]}>{nearest["alt"]} at this site'
        )

    context = (
        reference_seq[max(0, p - 1 - k) : p - 1]
        + alt
        + reference_seq[p : p + k]
    ).upper()
    s = sum(1 for sample in samples if context in sample.upper())
    if s < threshold:
        return (
            f'alternative context in {s} of {len(samples)} samples, '
            f'below the threshold {threshold}'
        )
    return (
        f'alternative context in {s} of {len(samples)} samples; '
        'not reported, needs review'
    )


def _run(
    out_path: Path,
    workdir: Path,
    seeds: list[int],
    executable: str,
) -> None:
    make_fixtures = _load_make_fixtures()

    lines = [
        '# Caller comparison: legacy (v1.3.0) and anchor-based caller',
        '',
        'Generated by `python tools/compare_callers.py`. '
        'k = 10, step 1, preset `virus`.',
        'Substitutions are compared as `(position, ref, alt)`; '
        'the legacy caller reports',
        'substitutions only.',
        '',
        '## Simulated classes',
        '',
        '200 samples of 10 000 bases sharing 10 planted substitutions; '
        'each sample is trimmed by',
        'up to 250 bases at each end. Truth: the planted substitutions.',
        '',
        '| seed | legacy reported | legacy precision | legacy recall '
        '| new reported | new precision | new recall |',
        '|---|---|---|---|---|---|---|',
    ]

    leg_tp = 0
    leg_rep = 0
    new_tp = 0
    new_rep = 0
    total_truth = 0

    for seed in seeds:
        sim_dir = workdir / 'sim' / f'seed_{seed}'
        make_fixtures.simulate(sim_dir, seed=seed)
        ref = sim_dir / 'reference.fasta'
        seq = sim_dir / 'variant.fasta'
        truth = _read_truth(sim_dir / 'truth.tsv')

        leg = legacy_calls(executable, ref, seq, sim_dir / 'legacy', k=10)
        new_rows, _, _ = new_calls(ref, seq, sim_dir / 'new', k=10)
        new_snps = {
            (r['pos'], r['ref'], r['alt'])
            for r in new_rows
            if r['type'] == 'SNP'
        }

        leg_p, leg_r = score(leg, truth)
        new_p, new_r = score(new_snps, truth)
        lines.append(
            f'| {seed} | {len(leg)} | {leg_p:.3f} | {leg_r:.3f} '
            f'| {len(new_snps)} | {new_p:.3f} | {new_r:.3f} |'
        )

        leg_tp += len(leg & truth)
        leg_rep += len(leg)
        new_tp += len(new_snps & truth)
        new_rep += len(new_snps)
        total_truth += len(truth)

    all_leg_p = 1.0 if leg_rep == 0 else leg_tp / leg_rep
    all_leg_r = 1.0 if total_truth == 0 else leg_tp / total_truth
    all_new_p = 1.0 if new_rep == 0 else new_tp / new_rep
    all_new_r = 1.0 if total_truth == 0 else new_tp / total_truth
    lines.append(
        f'| all | {leg_rep} | {all_leg_p:.3f} | {all_leg_r:.3f} '
        f'| {new_rep} | {all_new_p:.3f} | {all_new_r:.3f} |'
    )

    lines += [
        '',
        '## VOC classes',
        '',
        '| class | legacy | new SNP | new indels | shared '
        '| legacy-only | new-only |',
        '|---|---|---|---|---|---|---|',
    ]

    reference_seq = _read_fasta(VOC_REF)[0]
    leg_only_rows: list[tuple[str, tuple[int, str, str], str]] = []
    new_only_table: list[tuple[str, dict]] = []
    indel_table: list[tuple[str, dict]] = []

    for name in VOC_CLASSES:
        seq_path = VOC_DIR / f'{name}.fasta'
        leg = legacy_calls(
            executable, VOC_REF, seq_path, workdir / 'voc' / 'legacy', k=10
        )
        new_rows, threshold, _ = new_calls(
            VOC_REF, seq_path, workdir / 'voc' / 'new', k=10
        )
        new_snps = {
            (r['pos'], r['ref'], r['alt'])
            for r in new_rows
            if r['type'] == 'SNP'
        }
        new_indels = sorted(
            (r for r in new_rows if r['type'] in ('INS', 'DEL')),
            key=lambda r: r['pos'],
        )
        shared = leg & new_snps
        leg_only = sorted(leg - new_snps)
        new_only = sorted(
            (
                r
                for r in new_rows
                if r['type'] == 'SNP'
                and (r['pos'], r['ref'], r['alt']) not in leg
            ),
            key=lambda r: r['pos'],
        )

        lines.append(
            f'| {name} | {len(leg)} | {len(new_snps)} | {len(new_indels)} '
            f'| {len(shared)} | {len(leg_only)} | {len(new_only)} |'
        )

        if leg_only:
            samples = _read_fasta(seq_path)
            for call in leg_only:
                why = reason(
                    call, new_rows, reference_seq, samples, threshold, k=10
                )
                leg_only_rows.append((name, call, why))

        for r in new_only:
            new_only_table.append((name, r))
        for r in new_indels:
            indel_table.append((name, r))

    lines += [
        '',
        '### Legacy-only calls',
        '',
        '| class | call | reason |',
        '|---|---|---|',
    ]
    for name, (pos, ref, alt), why in leg_only_rows:
        lines.append(f'| {name} | {pos} {ref}>{alt} | {why} |')

    lines += [
        '',
        '### New-only substitutions',
        '',
        '| class | call | samples |',
        '|---|---|---|',
    ]
    for name, r in new_only_table:
        lines.append(
            f'| {name} | {r["pos"]} {r["ref"]}>{r["alt"]} '
            f'| {r["n_samples"]}/{r["n_total"]} |'
        )

    lines += [
        '',
        '### New indels',
        '',
        '| class | pos | ref | alt | samples |',
        '|---|---|---|---|---|',
    ]
    for name, r in indel_table:
        lines.append(
            f'| {name} | {r["pos"]} | {r["ref"]} | {r["alt"]} '
            f'| {r["n_samples"]}/{r["n_total"]} |'
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text('\n'.join(lines) + '\n', encoding='utf-8')


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--out', type=Path, default=Path('benchmarks/caller_comparison.md')
    )
    parser.add_argument('--workdir', type=Path, default=None)
    parser.add_argument(
        '--seeds', type=int, nargs='+', default=[1, 2, 3, 4, 5]
    )
    parser.add_argument(
        '--v1',
        default=None,
        help='GRAMEP 1.3.0 executable (default: $GRAMEP_V1)',
    )
    args = parser.parse_args()

    executable = args.v1 or v1_executable()
    if executable is None:
        parser.error(
            'GRAMEP 1.3.0 is needed: pass --v1 PATH or set GRAMEP_V1 '
            '(tools/build_v1.sh DIR builds it)'
        )
    check_v1(executable)

    if args.workdir is None:
        with tempfile.TemporaryDirectory() as tmp:
            _run(args.out, Path(tmp), args.seeds, executable)
    else:
        args.workdir.mkdir(parents=True, exist_ok=True)
        _run(args.out, args.workdir, args.seeds, executable)


if __name__ == '__main__':
    main()
