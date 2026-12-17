import ast
import re
import sys
import tomllib
from pathlib import Path

from gramep import utilrs

ROOT = Path(__file__).resolve().parents[2]

IMPORT_NAMES = {
    'scikit-learn': 'sklearn',
    'typing_extensions': 'typing_extensions',
}

LEGACY_TOKENS = (
    'train_test_split',
    'MinMaxScaler',
    'pickle',
    'joblib',
    'levenshtein',
    'Myers',
)


def _declared() -> set[str]:
    with (ROOT / 'pyproject.toml').open('rb') as fh:
        data = tomllib.load(fh)
    return {
        re.split(r'[<>=!~;\s\[]', d, maxsplit=1)[0].strip().lower()
        for d in data['project']['dependencies']
    }


def _import_name(dist: str) -> str:
    return IMPORT_NAMES.get(dist, dist.replace('-', '_'))


def _imported() -> set[str]:
    modules: set[str] = set()
    for path in (ROOT / 'python' / 'gramep').rglob('*.py'):
        tree = ast.parse(path.read_text(encoding='utf-8'))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    modules.add(alias.name.split('.')[0])
            elif (
                isinstance(node, ast.ImportFrom)
                and node.level == 0
                and node.module
            ):
                modules.add(node.module.split('.')[0])
    return modules


def test_declared_dependencies_are_imported() -> None:
    imported = _imported()
    missing = {
        dist for dist in _declared() if _import_name(dist) not in imported
    }
    assert not missing


def test_imported_packages_are_declared() -> None:
    declared_imports = {_import_name(dist) for dist in _declared()}
    ignored = sys.stdlib_module_names | {'gramep', 'plotly'}
    undeclared = _imported() - declared_imports - ignored
    assert not undeclared


def test_removed_dependencies() -> None:
    declared = _declared()
    assert 'biopython' not in declared
    assert 'thefuzz' not in declared


def test_no_v1_code() -> None:
    """GRAMEP 2.0 keeps no 1.x code (T6.9, T8.6)."""
    assert not (ROOT / 'crates' / 'gramep-py' / 'src' / 'legacy.rs').exists()
    hits = []
    for root, pattern in (
        (ROOT / 'python' / 'gramep', '*.py'),
        (ROOT / 'crates', '*.rs'),
    ):
        for path in root.rglob(pattern):
            text = path.read_text(encoding='utf-8')
            for token in LEGACY_TOKENS:
                if token in text:
                    hits.append((str(path.relative_to(ROOT)), token))
    assert not hits, f'legacy tokens found: {hits}'
    public = {n for n in dir(utilrs) if not n.startswith('_')}
    assert public == {'call_mutations', 'count_matrix', 'exclusive_kmers'}
