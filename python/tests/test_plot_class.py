import csv
import shutil
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app
from gramep.plots import plot_class

runner = CliRunner()

SYN_SNP_REF = 'tests/data/syn_snp/reference.fasta'
SYN_SNP_VAR = 'tests/data/syn_snp/variant.fasta'
SYN_SNP_ANN = 'tests/data/syn_snp/annotation.gff3'
PLOT_NAMES = (
    'density',
    'lollipop',
    'rainfall',
    'samples',
    'stability',
    'threshold',
)


def _run_syn_snp(save_path: Path, annotation_path: str | None = None) -> None:
    args = [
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
    ]
    if annotation_path is not None:
        args.extend(['--apath', annotation_path])
    result = runner.invoke(app, args)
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
    assert len(svgs) == 5


def test_no_mutations_still_plots(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path)
    class_dir = tmp_path / 'variant'
    for name in ('mutations.tsv', 'per_sample.tsv'):
        path = class_dir / name
        header = path.read_text(encoding='utf-8').splitlines()[0]
        path.write_text(f'{header}\n', encoding='utf-8')

    shutil.rmtree(class_dir / 'plots')
    svgs = plot_class(class_dir)

    assert len(svgs) == 6
    assert (class_dir / 'plots' / 'lollipop.svg').exists()


def test_missing_stability_skipped(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path)
    class_dir = tmp_path / 'variant'
    (class_dir / 'stability.tsv').unlink()
    shutil.rmtree(class_dir / 'plots')
    svgs = plot_class(class_dir)

    assert not (class_dir / 'plots' / 'stability.svg').exists()
    assert len(svgs) == 5


def test_plot_class_with_annotation(tmp_path: Path) -> None:
    _run_syn_snp(tmp_path, annotation_path=SYN_SNP_ANN)
    plots_dir = tmp_path / 'variant' / 'plots'
    expected = {
        f'{name}{ext}' for name in PLOT_NAMES for ext in ('.svg', '.tsv')
    } | {'lollipop_genes.tsv'}
    assert {p.name for p in plots_dir.iterdir()} == expected
    with (plots_dir / 'lollipop_genes.tsv').open(
        'r', encoding='utf-8', newline=''
    ) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert [r['name'] for r in rows] == ['geneA']
    assert rows[0]['start'] == '3000'
    assert rows[0]['end'] == '3080'
