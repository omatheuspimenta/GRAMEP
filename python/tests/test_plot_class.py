import csv
import shutil
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app
from gramep.plots import plot_class

runner = CliRunner()

SYN_SNP_REF = 'tests/data/syn_snp/reference.fasta'
SYN_SNP_VAR = 'tests/data/syn_snp/variant.fasta'
PLOT_NAMES = ('density', 'lollipop', 'rainfall', 'samples', 'threshold')


def _run_syn_snp(save_path: Path) -> None:
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            SYN_SNP_REF,
            '--spath',
            SYN_SNP_VAR,
            '-w',
            '15',
            '-s',
            '1',
            '--save-path',
            str(save_path),
        ],
    )
    assert result.exit_code == 0


def test_get_mutations_writes_plots(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path)
    plots_dir = tmp_path / 'variant' / 'plots'
    expected = {
        f'{name}{ext}' for name in PLOT_NAMES for ext in ('.svg', '.tsv')
    }
    assert {p.name for p in plots_dir.iterdir()} == expected


def test_density_instead_of_lollipop(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path)
    class_dir = tmp_path / 'variant'
    mut_path = class_dir / 'mutations.tsv'
    with mut_path.open('r', encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fieldnames = reader.fieldnames
        first = next(reader)
    assert fieldnames is not None
    rows = [
        {
            **first,
            'pos': str(i),
            'ref': 'A',
            'alt': 'C',
            'type': 'SNP',
            'fraction': '0.5',
        }
        for i in range(1, 302)
    ]
    with mut_path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(
            f, fieldnames=fieldnames, delimiter='\t', lineterminator='\n'
        )
        writer.writeheader()
        writer.writerows(rows)

    shutil.rmtree(class_dir / 'plots')
    svgs = plot_class(class_dir)

    assert not (class_dir / 'plots' / 'lollipop.svg').exists()
    assert (class_dir / 'plots' / 'density.svg').exists()
    assert len(svgs) == 4


def test_no_mutations_still_plots(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path)
    class_dir = tmp_path / 'variant'
    for name in ('mutations.tsv', 'per_sample.tsv'):
        path = class_dir / name
        header = path.read_text(encoding='utf-8').splitlines()[0]
        path.write_text(f'{header}\n', encoding='utf-8')

    shutil.rmtree(class_dir / 'plots')
    svgs = plot_class(class_dir)

    assert len(svgs) == 5
    assert (class_dir / 'plots' / 'lollipop.svg').exists()
