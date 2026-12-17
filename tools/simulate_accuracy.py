import argparse
import csv
import json
import random
import tempfile
from pathlib import Path

from gramep.config import run_config
from gramep.mutations import call_mutations_v2

OTHER_BASES = {'A': 'CGT', 'C': 'AGT', 'G': 'ACT', 'T': 'ACG'}


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    lines: list[str] = []
    for record_id, seq in records:
        lines.append(f'>{record_id}')
        for i in range(0, len(seq), 70):
            lines.append(seq[i : i + 70])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')


def _draw_positions(
    rng: random.Random,
    length: int,
    count: int = 20,
    min_gap: int = 150,
) -> list[int]:
    lo = 300
    hi = length - 300
    if hi - lo <= (count - 1) * min_gap:
        raise ValueError(
            f'length {length} too small for {count} events {min_gap} apart'
        )
    while True:
        positions: list[int] = []
        misses = 0
        while len(positions) < count:
            if misses < 200:
                p = rng.randrange(lo, hi)
                if all(abs(p - q) >= min_gap for q in positions):
                    positions.append(p)
                    misses = 0
                else:
                    misses += 1
            else:
                valid = [
                    p
                    for p in range(lo, hi)
                    if all(abs(p - q) >= min_gap for q in positions)
                ]
                if not valid:
                    break
                positions.append(rng.choice(valid))
                misses = 0
        if len(positions) == count:
            positions.sort()
            return positions


def _choose_del(rng: random.Random, ref: str, p: int) -> tuple[int, int]:
    while p < len(ref) - 10:
        for _ in range(50):
            del_len = rng.randint(1, 10)
            if ref[p - 1] != ref[p + del_len - 1]:
                return p, del_len
        p += 1
    raise RuntimeError('failed to place left-aligned deletion')


def _choose_ins(rng: random.Random, prev_base: str) -> str:
    ins_len = rng.randint(1, 10)
    while True:
        ins = ''.join(rng.choice('ACGT') for _ in range(ins_len))
        if ins[-1] != prev_base:
            return ins


def simulate(
    outdir: Path,
    seed: int,
    n: int = 200,
    length: int = 10_000,
) -> list[tuple[str, int, str, str]]:
    """Simulate a class with planted SNPs, deletions and insertions."""
    rng = random.Random(seed)
    ref = ''.join(rng.choice('ACGT') for _ in range(length))
    positions = _draw_positions(rng, length)
    kinds = ['SNP'] * 10 + ['DEL'] * 5 + ['INS'] * 5
    rng.shuffle(kinds)

    events: list[tuple[str, int, str, str]] = []
    edits: list[tuple[int, int, str]] = []
    for p, kind in zip(positions, kinds):
        if kind == 'SNP':
            alt = rng.choice(OTHER_BASES[ref[p]])
            events.append(('SNP', p + 1, ref[p], alt))
            edits.append((p, p + 1, alt))
        elif kind == 'DEL':
            del_p, del_len = _choose_del(rng, ref, p)
            ref_allele = ref[del_p - 1 : del_p + del_len]
            alt_allele = ref[del_p - 1]
            events.append(('DEL', del_p, ref_allele, alt_allele))
            edits.append((del_p, del_p + del_len, ''))
        else:
            anchor = ref[p - 1]
            ins = _choose_ins(rng, anchor)
            events.append(('INS', p, anchor, anchor + ins))
            edits.append((p, p, ins))

    edits.sort(key=lambda item: item[0], reverse=True)
    variant_chars = list(ref)
    for start, end, repl in edits:
        variant_chars[start:end] = list(repl)
    variant = ''.join(variant_chars)

    blocked: set[int] = set()
    offset = 0
    var_len = len(variant)
    for start, end, repl in sorted(edits, key=lambda item: item[0]):
        p_var = start + offset
        if start == end:
            ins_len = len(repl)
            lo_blk = max(0, p_var - 30)
            hi_blk = min(var_len, p_var + ins_len + 30)
            offset += ins_len
        elif end - start == 1 and len(repl) == 1:
            lo_blk = max(0, p_var - 29)
            hi_blk = min(var_len, p_var + 30)
        else:
            lo_blk = max(0, p_var - 30)
            hi_blk = min(var_len, p_var + 30)
            offset -= end - start
        blocked.update(range(lo_blk, hi_blk))

    valid_priv = [i for i in range(var_len) if i not in blocked]
    records: list[tuple[str, str]] = []
    for idx in range(1, n + 1):
        seq = list(variant)
        for q in rng.sample(valid_priv, 3):
            seq[q] = rng.choice(OTHER_BASES[seq[q]])
        left = rng.randint(0, 250)
        right = rng.randint(0, 250)
        records.append((f's{idx:03d}', ''.join(seq[left : var_len - right])))

    events.sort(key=lambda e: e[1])
    _write_fasta(outdir / 'reference.fasta', [('sim_ref', ref)])
    _write_fasta(outdir / 'variant.fasta', records)

    truth_lines = ['type\tpos\tref\talt']
    for kind, pos, ref_allele, alt_allele in events:
        truth_lines.append(f'{kind}\t{pos}\t{ref_allele}\t{alt_allele}')
    truth_path = outdir / 'truth.tsv'
    truth_path.parent.mkdir(parents=True, exist_ok=True)
    truth_path.write_text('\n'.join(truth_lines) + '\n', encoding='utf-8')
    return events


def evaluate_seed(workdir: Path, seed: int, k: int = 15) -> dict:
    """Simulate one seed, run the 2.0 caller, and return TP/reported/truth."""
    sim_dir = workdir / f'seed_{seed}'
    truth_events = simulate(sim_dir, seed=seed)
    ref = sim_dir / 'reference.fasta'
    seq = sim_dir / 'variant.fasta'
    calls_dir = sim_dir / 'calls'

    config = run_config('virus', k, 1, None, None, None)
    call_mutations_v2(
        reference_path=str(ref),
        sequence_path=str(seq),
        save_path=str(calls_dir),
        preset='virus',
        config=config,
    )

    mut_path = calls_dir / seq.stem / 'mutations.tsv'
    snp_rep: set[tuple[int, str, str]] = set()
    indel_rep: set[tuple[int, str, str]] = set()
    with mut_path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            event = (int(row['pos']), row['ref'], row['alt'])
            if row['type'] == 'SNP':
                snp_rep.add(event)
            elif row['type'] in ('INS', 'DEL'):
                indel_rep.add(event)

    snp_truth = {
        (pos, r, a) for kind, pos, r, a in truth_events if kind == 'SNP'
    }
    indel_truth = {
        (pos, r, a)
        for kind, pos, r, a in truth_events
        if kind in ('INS', 'DEL')
    }
    return {
        'seed': seed,
        'snp': (len(snp_rep & snp_truth), len(snp_rep), len(snp_truth)),
        'indel': (
            len(indel_rep & indel_truth),
            len(indel_rep),
            len(indel_truth),
        ),
    }


def _rate(num: int, den: int) -> float:
    return 1.0 if den == 0 else num / den


def _run(
    out_path: Path,
    json_path: Path,
    workdir: Path,
    seeds: list[int],
    k: int,
) -> None:
    results = [evaluate_seed(workdir, seed, k=k) for seed in seeds]
    lines = [
        '# Simulated substitution and indel accuracy',
        '',
        'Generated by `python tools/simulate_accuracy.py`. '
        f'k = {k}, step 1, preset `virus`.',
        '',
        '200 samples of 10 000 bases sharing 20 planted events '
        '(10 substitutions, 5 deletions and 5 insertions of 1-10 bases), '
        'each with 3 private substitutions at least 30 bases from every '
        'event and trimmed by up to 250 bases at each end.',
        '',
        '| seed | kind | truth | reported | precision | recall |',
        '|---|---|---|---|---|---|',
    ]

    pooled: dict[str, dict[str, int | float]] = {}
    for res in results:
        for key, label in (('snp', 'SNP'), ('indel', 'indel')):
            tp, rep, truth = res[key]
            prec = _rate(tp, rep)
            rec = _rate(tp, truth)
            lines.append(
                f'| {res["seed"]} | {label} | {truth} | {rep} '
                f'| {prec:.4f} | {rec:.4f} |'
            )

    for key, label in (('snp', 'SNP'), ('indel', 'indel')):
        tp = sum(res[key][0] for res in results)
        rep = sum(res[key][1] for res in results)
        truth = sum(res[key][2] for res in results)
        prec = _rate(tp, rep)
        rec = _rate(tp, truth)
        lines.append(
            f'| all | {label} | {truth} | {rep} | {prec:.4f} | {rec:.4f} |'
        )
        pooled[key] = {
            'precision': round(prec, 4),
            'recall': round(rec, 4),
            'truth': truth,
            'reported': rep,
        }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text('\n'.join(lines) + '\n', encoding='utf-8')

    payload = {
        'k': k,
        'seeds': seeds,
        'snp': pooled['snp'],
        'indel': pooled['indel'],
    }
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(
        json.dumps(payload, indent=2) + '\n', encoding='utf-8'
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--seeds', type=int, nargs='+', default=[1, 2, 3, 4, 5]
    )
    parser.add_argument('--k', type=int, default=15)
    parser.add_argument(
        '--out', type=Path, default=Path('benchmarks/accuracy.md')
    )
    parser.add_argument(
        '--json', type=Path, default=Path('benchmarks/accuracy.json')
    )
    parser.add_argument('--workdir', type=Path, default=None)
    args = parser.parse_args()

    if args.workdir is None:
        with tempfile.TemporaryDirectory() as tmp:
            _run(args.out, args.json, Path(tmp), args.seeds, args.k)
    else:
        args.workdir.mkdir(parents=True, exist_ok=True)
        _run(args.out, args.json, args.workdir, args.seeds, args.k)


if __name__ == '__main__':
    main()
