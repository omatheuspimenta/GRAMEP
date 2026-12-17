import re
import shutil
import subprocess
from pathlib import Path

import pytest

from gramep.naming import class_name

ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE = ROOT / 'workflows' / 'snakemake' / 'Snakefile'
NEXTFLOW = ROOT / 'workflows' / 'nextflow' / 'main.nf'

OUTPUTS = [
    'mutations.vcf',
    'mutations.tsv',
    'mutations.bed',
    'per_sample.tsv',
    'kmers.tsv',
    'threshold.tsv',
    'structural_signals.tsv',
    'density.bedGraph',
    'hotspots.tsv',
    'hotspots.bed',
    'consensus.fasta',
    'stability.tsv',
    'run.json',
    'report.html',
]

CLASS_NAME_RE = r'(\.(fasta|fa|fna|fas))?(\.(gz|bz2|xz|zst))?$'


def test_snakemake_declares_outputs():
    text = SNAKEFILE.read_text(encoding='utf-8')
    match = re.search(r'OUTPUTS\s*=\s*\[([^\]]+)\]', text, re.S)
    assert match is not None
    found = re.findall(r"'([^']+)'", match.group(1))
    assert found == OUTPUTS


def test_nextflow_declares_outputs():
    text = NEXTFLOW.read_text(encoding='utf-8')
    found = re.findall(r'path\s+"\$\{cls\}/([^"]+)"', text)
    assert found == OUTPUTS


@pytest.mark.parametrize(
    'name',
    ['variant.fasta', 'B.1.1.7.fasta', 'x.FA.gz', 'y.fna.zst', 'dir'],
)
def test_class_name_rule_matches_gramep(name):
    assert CLASS_NAME_RE in SNAKEFILE.read_text(encoding='utf-8')
    assert CLASS_NAME_RE in NEXTFLOW.read_text(encoding='utf-8')
    assert re.sub(CLASS_NAME_RE, '', name, flags=re.I) == class_name(name)


@pytest.mark.skipif(
    shutil.which('snakemake') is None,
    reason='snakemake is not installed',
)
def test_snakemake_dry_run():
    cmd = [
        'snakemake',
        '-s',
        str(SNAKEFILE),
        '-n',
        '--cores',
        '1',
        '--directory',
        str(ROOT),
    ]
    res = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


@pytest.mark.skipif(
    shutil.which('nextflow') is None,
    reason='nextflow is not installed',
)
def test_nextflow_preview(tmp_path):
    ref = ROOT / 'tests' / 'data' / 'syn_snp' / 'reference.fasta'
    samples = ROOT / 'tests' / 'data' / 'syn_snp' / 'variant.fasta'
    cmd = [
        'nextflow',
        'run',
        str(NEXTFLOW),
        '-preview',
        '--reference',
        str(ref),
        '--samples',
        str(samples),
        '--outdir',
        str(tmp_path),
    ]
    res = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
