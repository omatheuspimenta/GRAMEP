import time
from pathlib import Path

import pytest
from typer.testing import CliRunner

import gramep.analysis
from gramep.analysis import mutation_intersections
from gramep.cli import app

HEADER = (
    'contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\t'
    'n_kmers\tgene\tfeature_type\tproduct\n'
)

M1 = ('chr1', 10, 'A', 'C')
M2 = ('chr1', 20, 'G', 'T')
M3 = ('chr1', 30, 'C', 'A')
M4 = ('chr2', 5, 'T', 'G')


def _write(
    tmp_path: Path, name: str, labels: list[tuple[str, int, str, str]]
) -> None:
    folder = tmp_path / name
    folder.mkdir(parents=True, exist_ok=True)
    rows = [
        f'{c}\t{p}\t{r}\t{a}\tSNP\t1\t1\t1.000000\t1\t\t\t\n'
        for c, p, r, a in labels
    ]
    (folder / 'mutations.tsv').write_text(
        HEADER + ''.join(rows), encoding='utf-8'
    )


def test_three_classes(tmp_path):
    _write(tmp_path, 'A', [M1, M2, M3])
    _write(tmp_path, 'B', [M2, M3])
    _write(tmp_path, 'C', [M3, M4])

    result = mutation_intersections(str(tmp_path))

    assert result == {
        'A-B': ['chr1:20G>T', 'chr1:30C>A'],
        'A-C': ['chr1:30C>A'],
        'B-C': ['chr1:30C>A'],
        'A-B-C': ['chr1:30C>A'],
    }
    expected_tsv = (
        'classes\tn\tmutations\n'
        'A-B\t2\tchr1:20G>T,chr1:30C>A\n'
        'A-C\t1\tchr1:30C>A\n'
        'B-C\t1\tchr1:30C>A\n'
        'A-B-C\t1\tchr1:30C>A\n'
    )
    tsv = (tmp_path / 'intersections.tsv').read_text(encoding='utf-8')
    assert tsv == expected_tsv
    assert (tmp_path / 'intersections.png').is_file()


def test_selection(tmp_path):
    _write(tmp_path, 'A', [M1, M2, M3])
    _write(tmp_path, 'B', [M2, M3])
    _write(tmp_path, 'C', [M3, M4])

    assert mutation_intersections(str(tmp_path), 'B-A') == {
        'B-A': ['chr1:20G>T', 'chr1:30C>A']
    }
    with pytest.raises(ValueError, match='unknown class Z'):
        mutation_intersections(str(tmp_path), 'A-Z')
    with pytest.raises(ValueError, match='at least two different'):
        mutation_intersections(str(tmp_path), 'A')
    with pytest.raises(ValueError, match='at least two different'):
        mutation_intersections(str(tmp_path), 'A-A')


def test_upset_receives_full_sets(tmp_path, monkeypatch):
    _write(tmp_path, 'A', [M1, M2, M3])
    _write(tmp_path, 'B', [M2, M3])
    _write(tmp_path, 'C', [M3, M4])

    recorded: list[dict[str, set[str]]] = []
    real_from_contents = gramep.analysis.from_contents

    def _spy(contents):
        recorded.append(contents)
        return real_from_contents(contents)

    monkeypatch.setattr(gramep.analysis, 'from_contents', _spy)
    mutation_intersections(str(tmp_path))

    assert len(recorded) == 1
    assert recorded[0] == {
        'A': {'chr1:10A>C', 'chr1:20G>T', 'chr1:30C>A'},
        'B': {'chr1:20G>T', 'chr1:30C>A'},
        'C': {'chr1:30C>A', 'chr2:5T>G'},
    }


def test_twenty_classes_fast(tmp_path):
    for i in range(20):
        private = [('p', 100 * i + t + 1, 'A', 'C') for t in range(45)]
        shared = [
            ('s', j + 1, 'A', 'C')
            for j in range(20)
            if i in {(j + d) % 20 for d in range(5)}
        ]
        _write(tmp_path, f'c{i:02d}', private + shared)

    start = time.perf_counter()
    result = mutation_intersections(str(tmp_path))
    elapsed = time.perf_counter() - start

    assert elapsed < 5.0
    assert len(result) == 300
    assert result['c00-c01'] == ['s:1A>C', 's:18A>C', 's:19A>C', 's:20A>C']


def test_too_few_classes(tmp_path):
    _write(tmp_path, 'A', [M1])

    with pytest.raises(ValueError):
        mutation_intersections(str(tmp_path))

    res = CliRunner().invoke(
        app, ['get-intersection', '--save-path', str(tmp_path)]
    )
    assert res.exit_code == 2
