import hashlib
from collections import Counter, defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / 'tests' / 'data'
REF_SHA256 = '5bcf359468392ec6c410936b18b6b1735bf64217d7476497cace77b27de8aaf8'
REF_PREFIX = 'GACGGAAACACGTCTCTACGCCCCCGGCCGTGCGAGACTGATTTCTCAAAGCAGACCTAC'


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('>'):
            if header is not None:
                records.append((header, ''.join(chunks)))
            header = line[1:].strip().split()[0]
            chunks = []
        elif line:
            chunks.append(line.strip())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def test_reference_sha256() -> None:
    records = read_fasta(DATA / 'syn_snp' / 'reference.fasta')
    assert len(records) == 1
    record_id, seq = records[0]
    assert record_id == 'syn_ref'
    assert hashlib.sha256(seq.encode('ascii')).hexdigest() == REF_SHA256


def test_reference_prefix() -> None:
    records = read_fasta(DATA / 'syn_snp' / 'reference.fasta')
    assert records[0][1][:60] == REF_PREFIX


def test_syn_snp_record_count() -> None:
    records = read_fasta(DATA / 'syn_snp' / 'variant.fasta')
    assert [rid for rid, _ in records] == [f's{j:02d}' for j in range(1, 21)]
    assert all(len(seq) == 3200 for _, seq in records)


def test_syn_snp_truth_matches_sequences() -> None:
    ref_seq = read_fasta(DATA / 'syn_snp' / 'reference.fasta')[0][1]
    variants = dict(read_fasta(DATA / 'syn_snp' / 'variant.fasta'))

    truth_by_sample: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    lines = (DATA / 'syn_snp' / 'truth.tsv').read_text(encoding='utf-8')
    for line in lines.splitlines()[1:]:
        sample, _, pos, ref_base, alt_base = line.split('\t')
        truth_by_sample[sample].append((int(pos), ref_base, alt_base))

    for j in range(1, 21):
        sample_id = f's{j:02d}'
        seq = variants[sample_id]
        diff_positions = {
            i + 1 for i, (a, b) in enumerate(zip(ref_seq, seq)) if a != b
        }
        rows = truth_by_sample[sample_id]
        assert len(rows) == len(diff_positions)
        assert {pos for pos, _, _ in rows} == diff_positions
        for pos, ref_base, alt_base in rows:
            assert ref_base == ref_seq[pos - 1]
            assert alt_base == seq[pos - 1]

        sample_records = read_fasta(
            DATA / 'syn_snp' / 'samples' / f'{sample_id}.fasta'
        )
        assert sample_records == [('syn_ref', seq)]


def test_syn_snp_truth_counts() -> None:
    lines = (DATA / 'syn_snp' / 'truth.tsv').read_text(encoding='utf-8')
    counts = Counter(
        int(line.split('\t')[2]) for line in lines.splitlines()[1:]
    )
    assert counts[3050] == 20
    assert counts[3100] == 18
    assert counts[3150] == 2
    remaining = {
        pos: count
        for pos, count in counts.items()
        if pos not in {3050, 3100, 3150}
    }
    assert len(remaining) == 100
    assert all(count == 1 for count in remaining.values())


def test_syn_multi_contigs() -> None:
    ref_records = read_fasta(DATA / 'syn_multi' / 'reference.fasta')
    assert [(rid, len(seq)) for rid, seq in ref_records] == [
        ('chrA', 1200),
        ('chrB', 1000),
        ('chrC', 1000),
    ]
    for j in range(1, 21):
        sample_records = read_fasta(
            DATA / 'syn_multi' / 'samples' / f's{j:02d}.fasta'
        )
        assert [(rid, len(seq)) for rid, seq in sample_records] == [
            ('ctg1', 1000),
            ('ctg2', 1000),
            ('ctg3', 1200),
        ]


def test_syn_indel_lengths() -> None:
    ref_seq = read_fasta(DATA / 'syn_indel' / 'reference.fasta')[0][1]
    variants = read_fasta(DATA / 'syn_indel' / 'variant.fasta')
    assert len(variants) == 20
    for _, seq in variants:
        assert len(seq) == 3200
        assert seq != ref_seq


def test_edge_files_exist() -> None:
    edge_dir = DATA / 'syn_edge'
    expected = [
        'empty.fasta',
        'short.fasta',
        'with_n.fasta',
        'lower.fasta',
        'rna.fasta',
        'variant.fasta.gz',
        'B.1.1.7.fasta',
        'not_fasta.txt',
    ]
    for name in expected:
        assert (edge_dir / name).is_file()
    assert (edge_dir / 'empty.fasta').stat().st_size == 0


def test_syn_classes() -> None:
    classes_dir = DATA / 'syn_classes'
    ref_records = read_fasta(classes_dir / 'reference.fasta')
    assert ref_records == read_fasta(DATA / 'syn_snp' / 'reference.fasta')
    ref_seq = ref_records[0][1]

    x_records = read_fasta(classes_dir / 'X.fasta')
    assert x_records == read_fasta(DATA / 'syn_snp' / 'variant.fasta')

    y_records = read_fasta(classes_dir / 'Y.fasta')
    assert [rid for rid, _ in y_records] == [f'y{j:02d}' for j in range(1, 21)]
    for j, (_, seq) in enumerate(y_records, start=1):
        expected = [30 * (5 * (j - 1) + m) + 30 for m in range(5)]
        expected.append(3060)
        if j <= 18:
            expected.append(3110)
        if j <= 2:
            expected.append(3160)
        diff_positions = [
            i + 1 for i, (a, b) in enumerate(zip(ref_seq, seq)) if a != b
        ]
        assert diff_positions == sorted(expected)
