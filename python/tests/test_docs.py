import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
TUTORIALS = ['virus.md', 'bacterium.md', 'multi-chromosome.md']
OUTPUT_COLUMNS: dict[str, list[str]] = {
    'mutations-vcf.md': [
        '#CHROM',
        'POS',
        'ID',
        'REF',
        'ALT',
        'QUAL',
        'FILTER',
        'INFO',
        'AC',
        'AN',
        'AF',
        'NK',
        'TYPE',
    ],
    'mutations-tsv.md': [
        'contig',
        'pos',
        'ref',
        'alt',
        'type',
        'n_samples',
        'n_total',
        'fraction',
        'n_kmers',
        'gene',
        'feature_type',
        'product',
        'aa_change',
    ],
    'mutations-bed.md': ['contig', 'start0', 'end0', 'name'],
    'per-sample-tsv.md': ['sample', 'contig', 'pos', 'ref', 'alt', 'type'],
    'kmers-tsv.md': ['kmer', 'count', 'class'],
    'threshold-tsv.md': [
        'count_value',
        'n_kmers',
        'cumulative_kmers',
        'entropy_sum',
        'selected',
    ],
    'structural-signals-tsv.md': [
        'sample',
        'type',
        'contig1',
        'pos1',
        'contig2',
        'pos2',
        'length',
        'status',
    ],
    'density-bedgraph.md': ['contig', 'start0', 'end0', 'density_per_kb'],
    'hotspots-tsv.md': [
        'contig',
        'start0',
        'end0',
        'n_sites',
        'fold',
        'q_poisson',
        'q_nb',
        'confidence',
    ],
    'hotspots-bed.md': ['contig', 'start0', 'end0', 'confidence'],
    'stability-tsv.md': [
        'n_samples',
        'replicate',
        'threshold',
        'n_exclusive',
        'jaccard_to_full',
    ],
    'run-json.md': [
        'version',
        'command',
        'preset',
        'parameters',
        'k_selection',
        'seed',
        'inputs',
        'class',
        'counts',
        'stability',
        'warnings',
        'started',
        'wall_seconds',
        'peak_rss_bytes',
        'peak_tmp_bytes',
        'density',
    ],
    'intersections-tsv.md': ['classes', 'n', 'mutations'],
    'model-dir.md': [
        'kmers.txt',
        'model.skops',
        'metadata.json',
        'format',
        'k',
        'config',
        'classes',
        'n_features',
        'training_samples',
        'evaluation',
    ],
    'evaluation-tsv.md': [
        'fold',
        'n_train',
        'n_test',
        'n_features',
        'accuracy',
        'balanced_accuracy',
        'f1_macro',
        'mcc',
    ],
    'predictions-tsv.md': ['sample', 'predicted_class', 'probability'],
}


def test_mkdocs_strict(tmp_path):
    pytest.importorskip('mkdocs')
    cmd = [
        sys.executable,
        '-m',
        'mkdocs',
        'build',
        '--strict',
        '-d',
        str(tmp_path / 'site'),
    ]
    result = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_no_removed_commands():
    docs_dir = ROOT / 'docs'
    migration = docs_dir / 'migration.md'
    files = [p for p in docs_dir.rglob('*.md') if p != migration]
    files.append(ROOT / 'README.md')
    offenders = [
        str(p.relative_to(ROOT))
        for p in files
        if 'grid-search' in p.read_text(encoding='utf-8')
    ]
    assert offenders == []


def test_nav_files_exist():
    mkdocs_yml = (ROOT / 'mkdocs.yml').read_text(encoding='utf-8')
    in_nav = False
    nav_files: list[str] = []
    pattern = re.compile(r':\s*(\S+\.md)\s*$')
    for line in mkdocs_yml.splitlines():
        if line.startswith('nav:'):
            in_nav = True
            continue
        if in_nav:
            if line and not line.startswith((' ', '-')):
                break
            match = pattern.search(line)
            if match:
                nav_files.append(match.group(1))
    assert nav_files
    missing = [f for f in nav_files if not (ROOT / 'docs' / f).is_file()]
    assert missing == []


def _tagged_blocks(text: str) -> list[str]:
    lines = text.splitlines()
    blocks: list[str] = []
    i = 0
    while i < len(lines) - 1:
        if lines[i] == '<!-- test -->' and lines[i + 1] == '```bash':
            i += 2
            body: list[str] = []
            while i < len(lines) and lines[i] != '```':
                body.append(lines[i])
                i += 1
            if i < len(lines) and lines[i] == '```':
                blocks.append('\n'.join(body))
        i += 1
    return blocks


def test_tutorials_have_tested_commands():
    tutorials_dir = ROOT / 'docs' / 'tutorials'
    for name in TUTORIALS:
        text = (tutorials_dir / name).read_text(encoding='utf-8')
        blocks = _tagged_blocks(text)
        assert len(blocks) >= 2, name
        assert any('gramep ' in b for b in blocks), name


@pytest.mark.parametrize('name', TUTORIALS)
def test_docs_commands_run(tmp_path, name):
    bin_dir = Path(sys.executable).parent
    if not (bin_dir / 'gramep').exists():
        pytest.skip('gramep executable not found in Python bin directory')
    (tmp_path / 'data').symlink_to(ROOT / 'data')
    (tmp_path / 'tests').symlink_to(ROOT / 'tests')
    env = os.environ.copy()
    env['PATH'] = str(bin_dir) + os.pathsep + env.get('PATH', '')
    text = (ROOT / 'docs' / 'tutorials' / name).read_text(encoding='utf-8')
    for block in _tagged_blocks(text):
        result = subprocess.run(
            ['bash', '-euo', 'pipefail', '-c', block],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=300,
        )
        msg = (
            f'block failed:\n{block}\n'
            f'stdout:\n{result.stdout}\n'
            f'stderr:\n{result.stderr}'
        )
        assert result.returncode == 0, msg


@pytest.mark.parametrize('page,columns', OUTPUT_COLUMNS.items())
def test_output_pages(page: str, columns: list[str]) -> None:
    path = ROOT / 'docs' / 'outputs' / page
    assert path.is_file(), page
    text = path.read_text(encoding='utf-8')
    missing = [col for col in columns if f'`{col}`' not in text]
    assert missing == [], (page, missing)


def test_output_index_links_every_page() -> None:
    outputs_dir = ROOT / 'docs' / 'outputs'
    index_text = (outputs_dir / 'index.md').read_text(encoding='utf-8')
    pages = sorted(
        p.name for p in outputs_dir.glob('*.md') if p.name != 'index.md'
    )
    assert pages
    missing = [name for name in pages if name not in index_text]
    assert missing == []


def test_migration_covers_changes() -> None:
    text = (ROOT / 'docs' / 'migration.md').read_text(encoding='utf-8')
    required = [
        '--dictonary',
        '--dictionary',
        '--intersection-seletion',
        '--selection',
        '--mode',
        '--snps-max',
        '--create-report',
        '--chunk-size',
        '--min-word',
        '--max-word',
        '--min-step',
        '--max-step',
        'grid-search',
        '--word auto',
        '--force',
        'results.pdf',
        'intersections.txt',
        'report.html',
    ]
    missing = [item for item in required if item not in text]
    assert missing == []


def test_changelog_mentions_every_milestone() -> None:
    text = (ROOT / 'CHANGELOG.md').read_text(encoding='utf-8')
    header = '## 2.0.0 (unreleased)'
    assert header in text
    section = text.split(header, 1)[1].split('\n## ', 1)[0]
    missing = [f'(T{n}.' for n in range(1, 12) if f'(T{n}.' not in section]
    assert missing == []
