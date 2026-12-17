import hashlib
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
SEQ_PATH = 'data/VOCs/Delta.fasta'
ANNOT_PATH = (
    'data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff'
)


def _args(save_path: str) -> list[str]:
    return [
        'get-mutations',
        '--rpath',
        REF_PATH,
        '--spath',
        SEQ_PATH,
        '--apath',
        ANNOT_PATH,
        '--save-path',
        save_path,
        '-w',
        '10',
        '-s',
        '1',
    ]


def _digest(folder: Path) -> dict[str, str]:
    return {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.iterdir())
        if p.is_file()
    }


def test_rerun_does_not_duplicate(tmp_path):
    cmd = _args(str(tmp_path)) + ['--force']
    result1 = runner.invoke(app, cmd)
    assert result1.exit_code == 0

    out_dir = tmp_path / 'Delta'
    mutations = out_dir / 'mutations.tsv'
    first_lines = mutations.read_text().splitlines()

    result2 = runner.invoke(app, cmd)
    assert result2.exit_code == 0

    second_lines = mutations.read_text().splitlines()
    assert len(second_lines) == len(first_lines)
    assert sum(line.startswith('contig\tpos\t') for line in second_lines) == 1

    per_sample_lines = (out_dir / 'per_sample.tsv').read_text().splitlines()
    assert (
        sum(line.startswith('sample\tcontig\t') for line in per_sample_lines)
        == 1
    )


def test_rerun_without_force_fails(tmp_path):
    cmd = _args(str(tmp_path))
    result1 = runner.invoke(app, cmd)
    assert result1.exit_code == 0

    out_dir = tmp_path / 'Delta'
    before = _digest(out_dir)

    result2 = runner.invoke(app, cmd)
    assert result2.exit_code == 2
    assert '--force' in result2.output
    assert _digest(out_dir) == before
