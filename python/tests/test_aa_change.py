import csv
import gzip
from pathlib import Path

import pytest
from typer.testing import CliRunner

from gramep.aa_change import (
    _read_carriers,
    aa_changes,
    add_aa_column,
    feature_labels,
    read_gff,
    read_sequences,
    read_transcripts,
)
from gramep.cli import app

runner = CliRunner()

REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
ALPHA_PATH = 'data/VOCs/Alpha.fasta'
GFF_PATH = 'data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff'


def _event(
    contig: str,
    pos: int,
    ref: str,
    alt: str,
    kind: str = 'SNP',
) -> dict[str, str]:
    return {
        'contig': contig,
        'pos': str(pos),
        'ref': ref,
        'alt': alt,
        'type': kind,
    }


def _load(
    tmp_path: Path, fasta_text: str, gff_text: str
) -> tuple[list, dict[str, str]]:
    fa = tmp_path / 'ref.fa'
    gff = tmp_path / 'ann.gff3'
    fa.write_text(fasta_text, encoding='utf-8')
    gff.write_text(gff_text, encoding='utf-8')
    transcripts = read_transcripts(gff)
    names = {t.contig for t in transcripts}
    return transcripts, read_sequences(fa, names)


@pytest.mark.parametrize(
    ('pos', 'ref', 'alt', 'kind', 'expected'),
    [
        (8, 'C', 'A', 'SNP', 'gA:A2D'),
        (9, 'T', 'C', 'SNP', 'gA:A2A'),
        (2, 'C', 'T', 'SNP', ''),
        (19, 'G', 'T', 'SNP', 'gA:E6*'),
        (12, 'TTAT', 'T', 'DEL', 'gA:Y4del'),
        (15, 'T', 'TGGC', 'INS', 'gA:Y4_H5insG'),
        (17, 'A', 'AGGC', 'INS', 'gA:H5delinsQA'),
        (9, 'T', 'TA', 'INS', 'gA:Y3fs'),
        (7, 'GC', 'G', 'DEL', 'gA:A2fs'),
    ],
)
def test_c1_events(tmp_path, pos, ref, alt, kind, expected):
    seq = 'CCC' + 'ATGGCTTATTATCATGAATAA' + 'GGGGGG'
    gff = 'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA;gene=gA\n'
    transcripts, sequences = _load(tmp_path, f'>c1\n{seq}\n', gff)
    got = aa_changes(
        [_event('c1', pos, ref, alt, kind)], {}, transcripts, sequences
    )
    assert got == [expected]


def test_c1_joint_codons(tmp_path):
    seq = 'CCC' + 'ATGGCTTATTATCATGAATAA' + 'GGGGGG'
    gff = 'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA;gene=gA\n'
    transcripts, sequences = _load(tmp_path, f'>c1\n{seq}\n', gff)
    events = [_event('c1', 16, 'C', 'G'), _event('c1', 18, 'T', 'A')]
    shared = {
        ('c1', 16, 'C', 'G'): frozenset({'s1', 's2'}),
        ('c1', 18, 'T', 'A'): frozenset({'s1', 's2'}),
    }
    assert aa_changes(events, shared, transcripts, sequences) == [
        'gA:H5E',
        'gA:H5E',
    ]
    split = {
        ('c1', 16, 'C', 'G'): frozenset({'s1'}),
        ('c1', 18, 'T', 'A'): frozenset({'s2'}),
    }
    assert aa_changes(events, split, transcripts, sequences) == [
        'gA:H5D',
        'gA:H5Q',
    ]


@pytest.mark.parametrize(
    ('pos', 'ref', 'alt', 'kind', 'expected'),
    [
        (11, 'T', 'C', 'SNP', 'gB:K2R'),
        (6, 'AGGG', 'A', 'DEL', 'gB:P3del'),
        (9, 'G', 'GAAA', 'INS', 'gB:K2_P3insF'),
    ],
)
def test_c2_minus_strand(tmp_path, pos, ref, alt, kind, expected):
    seq = 'TTATCAGGGTTTCATTT'
    gff = 'c2\t.\tCDS\t4\t15\t.\t-\t0\tID=cB;gene=gB\n'
    transcripts, sequences = _load(tmp_path, f'>c2\n{seq}\n', gff)
    got = aa_changes(
        [_event('c2', pos, ref, alt, kind)], {}, transcripts, sequences
    )
    assert got == [expected]


@pytest.mark.parametrize(
    ('pos', 'ref', 'alt', 'expected'),
    [
        (9, 'T', 'G', 'gC:L4V'),
        (10, 'T', 'G', 'gC:L4*'),
        (7, 'C', 'A', 'gC:P3N'),
        (12, 'A', 'G', ''),
    ],
)
def test_c3_spliced_overlap(tmp_path, pos, ref, alt, expected):
    seq = 'ATGAAACTTTAA'
    gff = (
        'c3\t.\tCDS\t1\t7\t.\t+\t0\tID=cC;gene=gC\n'
        'c3\t.\tCDS\t7\t12\t.\t+\t0\tID=cC;gene=gC\n'
    )
    transcripts, sequences = _load(tmp_path, f'>c3\n{seq}\n', gff)
    got = aa_changes([_event('c3', pos, ref, alt)], {}, transcripts, sequences)
    assert got == [expected]


def test_c4_phase_one(tmp_path):
    seq = 'GATGTGGTAA'
    gff = 'c4\t.\tCDS\t1\t10\t.\t+\t1\tID=cD;Name=gD\n'
    transcripts, sequences = _load(tmp_path, f'>c4\n{seq}\n', gff)
    got = aa_changes([_event('c4', 7, 'G', 'A')], {}, transcripts, sequences)
    assert got == ['gD:W2*']


def test_c5_ambiguous_codon(tmp_path):
    seq = 'ATGNAATAA'
    gff = 'c5\t.\tCDS\t1\t9\t.\t+\t0\tID=cE;gene=gE\n'
    transcripts, sequences = _load(tmp_path, f'>c5\n{seq}\n', gff)
    got = aa_changes([_event('c5', 6, 'A', 'C')], {}, transcripts, sequences)
    assert got == ['gE:X2X']


def test_multiple_cds_and_dedup(tmp_path):
    seq = 'CCC' + 'ATGGCTTATTATCATGAATAA' + 'GGGGGG'
    gff_diff = (
        'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA1;gene=gA\n'
        'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA2;gene=gA2\n'
    )
    tr_diff, seqs = _load(tmp_path, f'>c1\n{seq}\n', gff_diff)
    assert aa_changes([_event('c1', 8, 'C', 'A')], {}, tr_diff, seqs) == [
        'gA:A2D;gA2:A2D'
    ]
    gff_same = (
        'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA1;gene=gA\n'
        'c1\t.\tCDS\t4\t24\t.\t+\t0\tID=cA2;gene=gA\n'
    )
    tr_same, seqs = _load(tmp_path, f'>c1\n{seq}\n', gff_same)
    assert aa_changes([_event('c1', 8, 'C', 'A')], {}, tr_same, seqs) == [
        'gA:A2D'
    ]


def test_read_transcripts_parsing(tmp_path):
    gff = tmp_path / 'test.gff3'
    gff.write_text(
        '##gff-version 3\n'
        'c1\t.\tgene\t1\t50\t.\t+\t.\tID=ign;gene=ignored\n'
        'c1\t.\tCDS\t1\t9\t.\t+\t.\tgene=a%3Bb;Name=n1;locus_tag=l1;ID=id1\n'
        'c1\t.\tCDS\t10\t18\t.\t+\t0\tName=n2;locus_tag=l2;ID=id2\n'
        'c1\t.\tCDS\t19\t27\t.\t+\t0\tlocus_tag=l3;ID=id3\n'
        'c1\t.\tCDS\t28\t36\t.\t+\t0\tID=id4\n'
        'c1\t.\tCDS\t37\t45\t.\t+\t0\tnote=no_name\n'
        'c2\t.\tCDS\t1\t6\t.\t-\t0\tParent=m1;gene=rev\n'
        'c2\t.\tCDS\t10\t15\t.\t-\t2\tParent=m1;gene=rev\n'
        '##FASTA\n'
        'c1\t.\tCDS\t50\t60\t.\t+\t0\tID=after;gene=after\n',
        encoding='utf-8',
    )
    trs = read_transcripts(gff)
    assert [t.name for t in trs] == ['a;b', 'n2', 'l3', 'CDS', 'CDS', 'rev']
    assert trs[0].phase == 0
    rev = trs[5]
    assert rev.segments == ((10, 15), (1, 6))
    assert rev.phase == 2


def test_feature_labels(tmp_path):
    gff = tmp_path / 'labels.gff3'
    gff.write_text(
        'c1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=BRCA1\n'
        'c1\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1;Name=BRCA1-201\n'
        'c1\t.\tCDS\t10\t90\t.\t+\t0\tID=c1;Parent=t1\n'
        'c1\t.\texon\t1\t100\t.\t+\t.\tParent=t1,t2\n'
        'c1\t.\tCDS\t200\t290\t.\t+\t0\tID=c2;gene=own;Parent=t1\n'
        'c1\t.\tCDS\t300\t390\t.\t+\t0\tID=c3;Name=nm\n'
        'c1\t.\tCDS\t400\t490\t.\t+\t0\tID=c4;locus_tag=lt\n'
        'c1\t.\tCDS\t500\t590\t.\t+\t0\tID=c5\n'
        'c1\t.\tCDS\t600\t690\t.\t+\t0\tID=a;Parent=b\n'
        'c1\t.\tCDS\t700\t790\t.\t+\t0\tID=b;Parent=a\n',
        encoding='utf-8',
    )
    assert feature_labels(read_gff(gff)) == [
        'BRCA1',
        'BRCA1',
        'BRCA1',
        'BRCA1',
        'own',
        'nm',
        'lt',
        '',
        '',
        '',
    ]


def test_transcript_name_from_parent_gene(tmp_path):
    gff = tmp_path / 'parent.gff3'
    gff.write_text(
        'c1\t.\tgene\t1\t100\t.\t+\t.\tID=g9;Name=geneX\n'
        'c1\t.\tCDS\t10\t90\t.\t+\t0\tID=cds1;Parent=g9\n',
        encoding='utf-8',
    )
    trs = read_transcripts(gff)
    assert [t.name for t in trs] == ['geneX']


def test_read_sequences_plain_and_gzip(tmp_path):
    content = '>c1 some description\nacgt\ntg\n>c2 other\nGGGG\n'
    plain = tmp_path / 'seqs.fa'
    plain.write_text(content, encoding='utf-8')
    gz = tmp_path / 'seqs.fa.bin'
    with gzip.open(gz, 'wt', encoding='utf-8') as fh:
        fh.write(content)
    expected = {'c1': 'ACGTTG'}
    assert read_sequences(plain, {'c1'}) == expected
    assert read_sequences(gz, {'c1'}) == expected


def test_add_aa_column_no_annotation_and_missing(tmp_path):
    missing_dir = tmp_path / 'empty'
    missing_dir.mkdir()
    add_aa_column(missing_dir, REF_PATH, None)
    assert not (missing_dir / 'mutations.tsv').exists()

    class_dir = tmp_path / 'cls'
    class_dir.mkdir()
    tsv = class_dir / 'mutations.tsv'
    original = (
        'contig\tpos\tref\talt\ttype\tgene\n'
        'c1\t8\tC\tA\tSNP\tgA\n'
        'c1\t9\tT\tC\tSNP\tgA\n'
    )
    tsv.write_text(original, encoding='utf-8')
    add_aa_column(class_dir, REF_PATH, None)
    lines = tsv.read_text(encoding='utf-8').splitlines()
    assert lines == [
        'contig\tpos\tref\talt\ttype\tgene\taa_change',
        'c1\t8\tC\tA\tSNP\tgA\t',
        'c1\t9\tT\tC\tSNP\tgA\t',
    ]


def test_add_aa_column_preserves_unicode_line_separator(tmp_path):
    tsv = tmp_path / 'mutations.tsv'
    header = 'contig\tpos\tref\talt\ttype\tproduct'
    row = 'c1\t8\tC\tA\tSNP\ta\u2028b'
    tsv.write_text(f'{header}\n{row}\n', encoding='utf-8')
    add_aa_column(tmp_path, REF_PATH, None)
    lines = tsv.read_text(encoding='utf-8').split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    assert len(lines) == 2
    assert lines == [f'{header}\taa_change', f'{row}\t']


def test_alpha_end_to_end(tmp_path):
    result = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            REF_PATH,
            '--spath',
            ALPHA_PATH,
            '--apath',
            GFF_PATH,
            '--word',
            '15',
            '--step',
            '1',
            '--save-path',
            str(tmp_path),
            '--no-interactive',
        ],
    )
    assert result.exit_code == 0, result.output
    tsv = tmp_path / 'Alpha' / 'mutations.tsv'
    with tsv.open('r', encoding='utf-8', newline='') as fh:
        by_pos = {
            int(row['pos']): row['aa_change']
            for row in csv.DictReader(fh, delimiter='\t')
        }
    expected = {
        241: '',
        913: 'ORF1ab:S216S',
        3037: 'ORF1ab:F924F',
        3267: 'ORF1ab:T1001I',
        5388: 'ORF1ab:A1708D',
        6954: 'ORF1ab:I2230T',
        11287: 'ORF1ab:S3675_F3677del',
        14408: 'ORF1ab:P4715L',
        21764: 'S:H69_V70del',
        21990: 'S:Y144del',
        23063: 'S:N501Y',
        23271: 'S:A570D',
        23403: 'S:D614G',
        23604: 'S:P681H',
        23709: 'S:T716I',
        24506: 'S:S982A',
        24914: 'S:D1118H',
        27972: 'ORF8:Q27*',
        28048: 'ORF8:R52I',
        28111: 'ORF8:Y73C',
        28270: '',
        28280: 'N:D3L',
        28281: 'N:D3L',
        28282: 'N:D3L',
        28977: 'N:S235F',
    }
    for pos, change in expected.items():
        assert by_pos[pos] == change, (pos, by_pos[pos], change)


def test_read_carriers_skips_support_none(tmp_path):
    tsv_path = tmp_path / 'per_sample.tsv'
    tsv_path.write_text(
        'sample\tcontig\tpos\tref\talt\ttype\tsupport\n'
        's1\tc\t10\tA\tC\tSNP\tkmer\n'
        's2\tc\t10\tA\tC\tSNP\tnone\n'
        's1\tc\t20\tA\tC\tSNP\tnone\n',
        encoding='utf-8',
    )
    assert _read_carriers(tsv_path) == {('c', 10, 'A', 'C'): frozenset({'s1'})}
