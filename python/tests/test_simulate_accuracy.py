import csv
import importlib.util
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _load_tool(name: str):
    path = ROOT / 'tools' / f'{name}.py'
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


simulate_accuracy = _load_tool('simulate_accuracy')


def _read_fasta(path: Path) -> list[tuple[str, str]]:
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


def _apply_events(
    ref_seq: str, events: list[tuple[str, int, str, str]]
) -> str:
    chars = list(ref_seq)
    for _, pos, ref_allele, alt_allele in sorted(
        events, key=lambda e: e[1], reverse=True
    ):
        start = pos - 1
        chars[start : start + len(ref_allele)] = list(alt_allele)
    return ''.join(chars)


def test_truth_is_left_aligned(tmp_path: Path) -> None:
    events = simulate_accuracy.simulate(tmp_path, seed=3, n=4, length=4000)
    assert len(events) == 20
    counts = Counter(kind for kind, _, _, _ in events)
    assert counts == {'SNP': 10, 'DEL': 5, 'INS': 5}

    ref_records = _read_fasta(tmp_path / 'reference.fasta')
    assert len(ref_records) == 1
    assert ref_records[0][0] == 'sim_ref'
    ref_seq = ref_records[0][1]
    assert len(ref_seq) == 4000

    with (tmp_path / 'truth.tsv').open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert [
        (r['type'], int(r['pos']), r['ref'], r['alt']) for r in rows
    ] == events

    for kind, pos, ref_allele, alt_allele in events:
        if kind == 'SNP':
            assert len(ref_allele) == 1
            assert len(alt_allele) == 1
            assert ref_allele != alt_allele
            assert ref_allele == ref_seq[pos - 1]
        elif kind == 'DEL':
            assert ref_allele[0] == alt_allele
            assert len(ref_allele) >= 2
            assert ref_allele[0] != ref_allele[-1]
            assert ref_allele == ref_seq[pos - 1 : pos - 1 + len(ref_allele)]
        else:
            assert len(ref_allele) == 1
            assert len(alt_allele) >= 2
            assert alt_allele[0] == ref_allele
            assert alt_allele[-1] != ref_allele
            assert ref_allele == ref_seq[pos - 1]


def test_samples_carry_events(tmp_path: Path) -> None:
    length = 4000
    events = simulate_accuracy.simulate(tmp_path, seed=2, n=4, length=length)
    ref_seq = _read_fasta(tmp_path / 'reference.fasta')[0][1]
    variant = _apply_events(ref_seq, events)
    net_indel = sum(len(a) - len(r) for _, _, r, a in events)
    assert len(variant) == length + net_indel

    samples = _read_fasta(tmp_path / 'variant.fasta')
    assert [sid for sid, _ in samples] == ['s001', 's002', 's003', 's004']

    for _, seq in samples:
        assert length - 500 + net_indel <= len(seq) <= length + net_indel
        step = len(seq) // 5
        left = None
        for idx in range(1, 5):
            offset = idx * step
            anchor = seq[offset : offset + 50]
            pos = variant.find(anchor)
            if pos != -1:
                left = pos - offset
                break
        assert left is not None
        assert 0 <= left <= 250
        trimmed = variant[left : left + len(seq)]
        diffs = sum(a != b for a, b in zip(trimmed, seq))
        assert diffs <= 3


def test_evaluate_seed_finds_events(tmp_path: Path) -> None:
    res = simulate_accuracy.evaluate_seed(tmp_path, seed=1)
    snp_tp, snp_rep, snp_truth = res['snp']
    indel_tp, indel_rep, indel_truth = res['indel']
    assert snp_truth == 10
    assert indel_truth == 10
    assert snp_rep > 0
    assert indel_rep > 0
    assert snp_tp / snp_rep == 1.0
    assert snp_tp / snp_truth >= 0.8
    assert indel_tp / indel_rep >= 0.8
    assert indel_tp / indel_truth >= 0.6
