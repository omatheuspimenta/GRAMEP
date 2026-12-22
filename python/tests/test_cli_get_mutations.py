from pytest import mark
from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
SEQ_PATH = 'data/VOCs/'
ANNOT_PATH = (
    'data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff'
)


def test_stdout():
    result = runner.invoke(app, ['--version'])
    assert result.exit_code == 0


def test_stdout_without_version():
    result = runner.invoke(app)
    assert result.exit_code == 0


@mark.parametrize(
    'variant',
    [
        'Alpha.fasta',
        'Beta.fasta',
        'Delta.fasta',
        'Gamma.fasta',
    ],
)
def test_get_mutations_voc(variant, tmp_path):
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF_PATH,
            '--spath',
            SEQ_PATH + variant,
            '--apath',
            ANNOT_PATH,
            '--save-path',
            str(tmp_path),
            '-w',
            '10',
            '-s',
            '1',
        ],
    )
    assert result.exit_code == 0
    assert 'Mutations:' in result.output
    class_name = variant.removesuffix('.fasta')
    tsv = tmp_path / class_name / 'mutations.tsv'
    header = tsv.read_text(encoding='utf-8').splitlines()[0]
    assert header == (
        'contig\tpos\tref\talt\ttype\tn_samples\tn_total\tfraction\t'
        'n_kmers\tgene\tfeature_type\tproduct\taa_change'
    )


def test_get_mutations_no_exclusive_kmers(tmp_path):
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF_PATH,
            '--spath',
            SEQ_PATH + 'Omicron.fasta',
            '--save-path',
            str(tmp_path),
            '-w',
            '3',
            '-s',
            '1',
        ],
    )
    assert result.exit_code == 0
    assert 'Mutations: 0 events' in result.output
    tsv = tmp_path / 'Omicron' / 'mutations.tsv'
    lines = tsv.read_text(encoding='utf-8').splitlines()
    assert len(lines) == 1


def test_get_intersection_default(caplog, mutations_dir):
    result = runner.invoke(
        app,
        ['get-intersection', '--save-path', mutations_dir, '--force'],
    )
    assert result.exit_code == 0
    assert 'Done!' in caplog.text


@mark.parametrize(
    'intersection_seletion', ['Beta-Delta', 'Beta-Alpha', 'Beta-Delta-Alpha']
)
def test_get_intersection_with_selection(
    intersection_seletion, caplog, mutations_dir
):
    result = runner.invoke(
        app,
        [
            'get-intersection',
            '--save-path',
            mutations_dir,
            '--intersection-seletion',
            intersection_seletion,
            '--force',
        ],
    )
    assert result.exit_code == 0
    assert 'Done!' in caplog.text


def test_get_mutations_all_dict(caplog, tmp_path):
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF_PATH,
            '--spath',
            SEQ_PATH + 'Alpha.fasta',
            '--save-path',
            str(tmp_path),
            '-w',
            '10',
            '-s',
            '1',
            '-d',
            'ALL',
        ],
    )
    assert result.exit_code == 0
    assert 'Done!' in caplog.text


def test_get_only_kmers(caplog, mutations_dir):
    result = runner.invoke(
        app,
        [
            'get-only-kmers',
            '--rpath',
            REF_PATH,
            '--spath',
            SEQ_PATH + 'Alpha.fasta',
            '-w',
            '10',
            '-s',
            '1',
            '--save-path',
            mutations_dir,
            '--force',
        ],
    )
    assert result.exit_code == 0
    assert 'Done!' in caplog.text
