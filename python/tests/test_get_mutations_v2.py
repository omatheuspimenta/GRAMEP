from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()

SYN_SNP_REF = 'tests/data/syn_snp/reference.fasta'
SYN_SNP_VAR = 'tests/data/syn_snp/variant.fasta'
SYN_INDEL_REF = 'tests/data/syn_indel/reference.fasta'
SYN_INDEL_VAR = 'tests/data/syn_indel/variant.fasta'
SYN_MULTI_REF = 'tests/data/syn_multi/reference.fasta'
SYN_MULTI_DIR = 'tests/data/syn_multi/samples'


def _run(*args: str):
    return runner.invoke(app, ['get-mutations', *args])


def _rows(path: Path) -> list[str]:
    return path.read_text(encoding='utf-8').splitlines()[1:]


def test_syn_snp_mutations(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 0
    assert _rows(tmp_path / 'variant' / 'mutations.tsv') == [
        'syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\t\t\t',
        'syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\t\t\t',
    ]
    assert len(_rows(tmp_path / 'variant' / 'per_sample.tsv')) == 38
    assert _rows(tmp_path / 'variant' / 'structural_signals.tsv') == []
    vcf = (tmp_path / 'variant' / 'mutations.vcf').read_text(encoding='utf-8')
    assert vcf.splitlines()[-2:] == [
        'syn_ref\t3050\t.\tA\tC\t.\t.\tAC=20;AN=20;AF=1.000000;NK=15;TYPE=SNP',
        'syn_ref\t3100\t.\tC\tG\t.\t.\tAC=18;AN=20;AF=0.900000;NK=15;TYPE=SNP',
    ]
    bed = (tmp_path / 'variant' / 'mutations.bed').read_text(encoding='utf-8')
    assert bed == 'syn_ref\t3049\t3050\tA>C\nsyn_ref\t3099\t3100\tC>G\n'
    consensus = (tmp_path / 'variant' / 'consensus.fasta').read_text(
        encoding='utf-8'
    )
    assert consensus.splitlines()[0] == '>syn_ref'
    assert 'Mutations: 2 events' in result.output


def test_syn_multi_mutations(tmp_path):
    result = _run(
        '--rpath',
        SYN_MULTI_REF,
        '--spath',
        SYN_MULTI_DIR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 0
    assert _rows(tmp_path / 'samples' / 'mutations.tsv') == [
        'chrC\t850\tA\tC\tSNP\t20\t20\t1.000000\t15\t\t\t',
        'chrC\t900\tC\tG\tSNP\t18\t20\t0.900000\t15\t\t\t',
    ]
    assert 'Preset: assembly' in result.output


def test_syn_indel_mutations(tmp_path):
    result = _run(
        '--rpath',
        SYN_INDEL_REF,
        '--spath',
        SYN_INDEL_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 0
    assert _rows(tmp_path / 'variant' / 'mutations.tsv') == [
        'syn_ref\t999\tCACG\tC\tDEL\t20\t20\t1.000000\t13\t\t\t',
        'syn_ref\t2000\tA\tAACG\tINS\t20\t20\t1.000000\t17\t\t\t',
    ]


def test_step_unsupported(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '2',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 2
    assert (
        'step 2 is not supported by get-mutations; use --step 1'
        in result.output
    )
    assert not (tmp_path / 'variant' / 'mutations.tsv').exists()


def test_mode_deprecated(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--mode',
        'indels',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 0
    assert '--mode is deprecated' in result.output
    assert (tmp_path / 'variant' / 'mutations.tsv').exists()


def test_legacy_options_removed(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--create-report',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 2


def test_annotation_columns(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--apath',
        'tests/data/syn_snp/annotation.gff3',
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 0
    assert _rows(tmp_path / 'variant' / 'mutations.tsv') == [
        'syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\tgeneA\tgene\t',
        'syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\tcdsB\tCDS\tprotein B',
    ]


def test_invalid_annotation(tmp_path):
    bad = tmp_path / 'bad.gff3'
    bad.write_text(
        '##gff-version 3\nsyn_ref\tgramep\tgene\n', encoding='utf-8'
    )
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--apath',
        str(bad),
        '--save-path',
        str(tmp_path / 'out'),
    )
    assert result.exit_code == 2
    assert 'line 2' in result.output
    assert not (tmp_path / 'out' / 'variant' / 'kmers.tsv').exists()


def test_missing_annotation(tmp_path):
    result = _run(
        '--rpath',
        SYN_SNP_REF,
        '--spath',
        SYN_SNP_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--apath',
        str(tmp_path / 'none.gff3'),
        '--save-path',
        str(tmp_path),
    )
    assert result.exit_code == 2
