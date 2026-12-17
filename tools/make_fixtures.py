import argparse
import gzip
import random
from pathlib import Path

COMP = str.maketrans('ACGTacgt', 'TGCAtgca')
NEXT = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}


def gen(length: int) -> str:
    state = 42
    bases: list[str] = []
    for _ in range(length):
        state = (state * 6364136223846793005 + 1442695040888963407) % 2**64
        bases.append('ACGT'[state >> 62])
    return ''.join(bases)


REF = gen(3200)


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def sample_positions(j: int) -> list[int]:
    positions = [30 * (5 * (j - 1) + m) + 20 for m in range(5)]
    positions.append(3050)
    if j <= 18:
        positions.append(3100)
    if j <= 2:
        positions.append(3150)
    return sorted(positions)


def sample_sequence(j: int) -> str:
    seq = list(REF)
    for pos in sample_positions(j):
        idx = pos - 1
        seq[idx] = NEXT[seq[idx]]
    return ''.join(seq)


def class_y_positions(j: int) -> list[int]:
    positions = [30 * (5 * (j - 1) + m) + 30 for m in range(5)]
    positions.append(3060)
    if j <= 18:
        positions.append(3110)
    if j <= 2:
        positions.append(3160)
    return sorted(positions)


def class_y_sequence(j: int) -> str:
    seq = list(REF)
    for pos in class_y_positions(j):
        idx = pos - 1
        seq[idx] = NEXT[seq[idx]]
    return ''.join(seq)


def fasta_text(records: list[tuple[str, str]]) -> str:
    lines: list[str] = []
    for record_id, seq in records:
        lines.append(f'>{record_id}')
        for i in range(0, len(seq), 70):
            lines.append(seq[i : i + 70])
    return '\n'.join(lines) + '\n'


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(fasta_text(records).encode('ascii'))


def _write_syn_snp(outdir: Path, samples: list[tuple[str, str]]) -> None:
    snp_dir = outdir / 'syn_snp'
    write_fasta(snp_dir / 'reference.fasta', [('syn_ref', REF)])
    write_fasta(snp_dir / 'variant.fasta', samples)

    for sample_id, seq in samples:
        write_fasta(
            snp_dir / 'samples' / f'{sample_id}.fasta',
            [('syn_ref', seq)],
        )

    truth_lines = ['sample\tcontig\tpos\tref\talt']
    for j in range(1, 21):
        sample_id = f's{j:02d}'
        for pos in sample_positions(j):
            ref_base = REF[pos - 1]
            alt_base = NEXT[ref_base]
            truth_lines.append(
                f'{sample_id}\tsyn_ref\t{pos}\t{ref_base}\t{alt_base}'
            )
    truth_path = snp_dir / 'truth.tsv'
    truth_path.parent.mkdir(parents=True, exist_ok=True)
    truth_path.write_bytes(('\n'.join(truth_lines) + '\n').encode('ascii'))

    gff_lines = [
        '##gff-version 3',
        'syn_ref\tgramep\tgene\t3000\t3080\t.\t+\t.\tID=geneA;Name=geneA',
        (
            'syn_ref\tgramep\tCDS\t3090\t3120\t.\t+\t0\t'
            'ID=cdsB;Name=cdsB;product=protein B'
        ),
    ]
    gff_path = snp_dir / 'annotation.gff3'
    gff_path.write_bytes(('\n'.join(gff_lines) + '\n').encode('ascii'))


def _write_syn_multi(outdir: Path, samples: list[tuple[str, str]]) -> None:
    multi_dir = outdir / 'syn_multi'
    write_fasta(
        multi_dir / 'reference.fasta',
        [
            ('chrA', REF[0:1200]),
            ('chrB', REF[1200:2200]),
            ('chrC', REF[2200:3200]),
        ],
    )
    for sample_id, seq in samples:
        write_fasta(
            multi_dir / 'samples' / f'{sample_id}.fasta',
            [
                ('ctg1', seq[2200:3200]),
                ('ctg2', revcomp(seq[1200:2200])),
                ('ctg3', seq[0:1200]),
            ],
        )


def _write_syn_indel(outdir: Path) -> None:
    indel_dir = outdir / 'syn_indel'
    write_fasta(indel_dir / 'reference.fasta', [('syn_ref', REF)])
    indel_seq = REF[0:1000] + REF[1003:2000] + 'ACG' + REF[2000:3200]
    records = [(f's{j:02d}', indel_seq) for j in range(1, 21)]
    write_fasta(indel_dir / 'variant.fasta', records)


def _write_syn_edge(outdir: Path, samples: list[tuple[str, str]]) -> None:
    edge_dir = outdir / 'syn_edge'
    edge_dir.mkdir(parents=True, exist_ok=True)

    (edge_dir / 'empty.fasta').write_bytes(b'')
    write_fasta(edge_dir / 'short.fasta', [('short', REF[0:10])])

    s1_seq = samples[0][1]
    with_n_seq = s1_seq[:99] + 'NNNNN' + s1_seq[104:]
    write_fasta(edge_dir / 'with_n.fasta', [('s01', with_n_seq)])

    write_fasta(
        edge_dir / 'lower.fasta',
        [(sid, seq.lower()) for sid, seq in samples],
    )
    write_fasta(
        edge_dir / 'rna.fasta',
        [(sid, seq.replace('T', 'U')) for sid, seq in samples],
    )

    variant_bytes = fasta_text(samples).encode('ascii')
    gz_path = edge_dir / 'variant.fasta.gz'
    with gz_path.open('wb') as f_out:
        with gzip.GzipFile(
            filename='', mode='wb', fileobj=f_out, mtime=0
        ) as gz_out:
            gz_out.write(variant_bytes)

    (edge_dir / 'B.1.1.7.fasta').write_bytes(variant_bytes)
    (edge_dir / 'not_fasta.txt').write_bytes(b'hello\n')


def _write_syn_classes(outdir: Path, samples: list[tuple[str, str]]) -> None:
    classes_dir = outdir / 'syn_classes'
    write_fasta(classes_dir / 'reference.fasta', [('syn_ref', REF)])
    write_fasta(classes_dir / 'X.fasta', samples)
    y_records = [(f'y{j:02d}', class_y_sequence(j)) for j in range(1, 21)]
    write_fasta(classes_dir / 'Y.fasta', y_records)


def simulate(
    outdir: Path,
    n: int = 200,
    length: int = 10000,
    substitutions: int = 10,
    variation: float = 0.05,
    seed: int = 1,
) -> None:
    rng = random.Random(seed)
    ref = ''.join(rng.choice('ACGT') for _ in range(length))
    positions = sorted(rng.sample(range(length), substitutions))  # 0-based
    mutated = list(ref)
    for p in positions:
        mutated[p] = NEXT[mutated[p]]
    mutated = ''.join(mutated)
    max_trim = int(length * variation / 2)
    records = []
    for i in range(1, n + 1):
        left = rng.randint(0, max_trim)
        right = rng.randint(0, max_trim)
        records.append((f'sim{i:03d}', mutated[left : length - right]))

    write_fasta(outdir / 'reference.fasta', [('sim_ref', ref)])
    write_fasta(outdir / 'variant.fasta', records)

    truth_lines = ['pos\tref\talt']
    for p in positions:
        truth_lines.append(f'{p + 1}\t{ref[p]}\t{NEXT[ref[p]]}')
    truth_path = outdir / 'truth.tsv'
    truth_path.parent.mkdir(parents=True, exist_ok=True)
    truth_path.write_bytes(('\n'.join(truth_lines) + '\n').encode('ascii'))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument('outdir', type=Path)
    parser.add_argument('--simulate', action='store_true')
    parser.add_argument('--n', type=int, default=200)
    parser.add_argument('--length', type=int, default=10000)
    parser.add_argument('--substitutions', type=int, default=10)
    parser.add_argument('--variation', type=float, default=0.05)
    parser.add_argument('--seed', type=int, default=1)
    args = parser.parse_args()

    if args.simulate:
        simulate(
            args.outdir,
            n=args.n,
            length=args.length,
            substitutions=args.substitutions,
            variation=args.variation,
            seed=args.seed,
        )
        return

    outdir = args.outdir
    samples = [(f's{j:02d}', sample_sequence(j)) for j in range(1, 21)]

    _write_syn_snp(outdir, samples)
    _write_syn_multi(outdir, samples)
    _write_syn_indel(outdir)
    _write_syn_edge(outdir, samples)
    _write_syn_classes(outdir, samples)


if __name__ == '__main__':
    main()
