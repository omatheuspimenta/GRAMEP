import json
import random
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
        'syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\t\t\t\t',
        'syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\t\t\t\t',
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
        'chrC\t850\tA\tC\tSNP\t20\t20\t1.000000\t15\t\t\t\t',
        'chrC\t900\tC\tG\tSNP\t18\t20\t0.900000\t15\t\t\t\t',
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
        'syn_ref\t999\tCACG\tC\tDEL\t20\t20\t1.000000\t13\t\t\t\t',
        'syn_ref\t2000\tA\tAACG\tINS\t20\t20\t1.000000\t17\t\t\t\t',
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
        'syn_ref\t3050\tA\tC\tSNP\t20\t20\t1.000000\t15\tgeneA\tgene\t\t',
        (
            'syn_ref\t3100\tC\tG\tSNP\t18\t20\t0.900000\t15\t'
            'cdsB\tCDS\tprotein B\tcdsB:S4*'
        ),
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


def test_callable_rule_rescues_masked_carriers(tmp_path):
    rng = random.Random(7)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    alt = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
    carrier = ref[:1499] + alt[ref[1499]] + ref[1500:]
    masked = carrier[:1492] + 'N' + carrier[1493:1506] + 'N' + carrier[1507:]
    ref_path = tmp_path / 'ref.fasta'
    ref_path.write_text(f'>r\n{ref}\n', encoding='utf-8')
    records = [f'>m{i}\n{masked}\n' for i in range(7)]
    records += [f'>c{i}\n{carrier}\n' for i in range(3)]
    cls_path = tmp_path / 'cls.fasta'
    cls_path.write_text(''.join(records), encoding='utf-8')
    out_dir = tmp_path / 'out'
    result = _run(
        '--rpath',
        str(ref_path),
        '--spath',
        str(cls_path),
        '--save-path',
        str(out_dir),
        '-w',
        '15',
        '-s',
        '1',
    )
    assert result.exit_code == 0
    cls_dir = out_dir / 'cls'
    run_data = json.loads((cls_dir / 'run.json').read_text(encoding='utf-8'))
    counts = run_data['counts']
    assert counts['threshold'] == 10
    assert counts['n_exclusive'] == 0
    assert counts['n_rescued'] == 15
    assert counts['max_ambiguous_samples'] == 7
    header = (cls_dir / 'mutations.tsv').read_text(encoding='utf-8')
    lines = header.splitlines()
    assert len(lines) == 2
    row = dict(zip(lines[0].split('\t'), lines[1].split('\t')))
    assert row['pos'] == '1500'
    assert row['n_samples'] == '3'
    assert row['n_total'] == '10'
    kmers = [line.split('\t') for line in _rows(cls_dir / 'kmers.tsv')]
    rescued = [cols for cols in kmers if cols[2] == 'exclusive_callable']
    assert len(rescued) == 15
    assert all(cols[1] == '3' for cols in rescued)
    stability_text = (cls_dir / 'stability.tsv').read_text(encoding='utf-8')
    stability_lines = stability_text.splitlines()
    last = dict(
        zip(stability_lines[0].split('\t'), stability_lines[-1].split('\t'))
    )
    assert last['n_samples'] == '10'
    assert last['n_exclusive'] == '15'
