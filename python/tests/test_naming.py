from pytest import mark
from typer.testing import CliRunner

from gramep.cli import app
from gramep.naming import class_name, discover_sequence_files

runner = CliRunner()


@mark.parametrize(
    ('path', 'expected'),
    [
        ('data/VOCs/Alpha.fasta', 'Alpha'),
        ('x/B.1.1.7.fasta', 'B.1.1.7'),
        ('x/B.1.1.7.fa.gz', 'B.1.1.7'),
        ('x/sample.FNA', 'sample'),
        ('x/noext', 'noext'),
    ],
)
def test_class_name(path, expected):
    assert class_name(path) == expected


def test_dotted_name_end_to_end(tmp_path):
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            'tests/data/syn_snp/reference.fasta',
            '--spath',
            'tests/data/syn_edge/B.1.1.7.fasta',
            '--save-path',
            str(tmp_path),
            '-w',
            '15',
            '-s',
            '1',
        ],
    )
    assert result.exception is None or isinstance(result.exception, SystemExit)
    assert (tmp_path / 'B.1.1.7').is_dir()
    assert not (tmp_path / 'B').exists()


def _create_sample_files(tmp_path):
    for name in ('a.fasta', 'b.fa', 'c.fna.gz', 'd.txt'):
        (tmp_path / name).write_text('>x\nACGT\n')


def test_discovery_extensions(tmp_path):
    _create_sample_files(tmp_path)
    classes = [class_name(p) for p in discover_sequence_files(tmp_path)]
    assert {'a', 'b'} <= set(classes)
    assert 'd' not in classes


@mark.xfail(reason='compressed input is read from T3.4 on', strict=False)
def test_discovery_extensions_compressed(tmp_path):
    _create_sample_files(tmp_path)
    classes = [class_name(p) for p in discover_sequence_files(tmp_path)]
    assert 'c' in classes
