import tomllib
from pathlib import Path

from gramep import utilrs

ROOT = Path(__file__).resolve().parents[2]


def test_abi3_feature() -> None:
    pyproject = tomllib.loads((ROOT / 'pyproject.toml').read_text())
    assert 'pyo3/abi3-py314' in pyproject['tool']['maturin']['features']
    cargo = (ROOT / 'crates' / 'gramep-py' / 'Cargo.toml').read_text()
    assert 'abi3' not in cargo


def test_extension_is_abi3() -> None:
    assert utilrs.__file__ is not None
    assert '.abi3.' in Path(utilrs.__file__).name


def test_release_matrix() -> None:
    workflow = (ROOT / '.github' / 'workflows' / 'release.yml').read_text()
    for token in (
        'musllinux_1_2',
        'aarch64',
        'x86_64',
        'test-wheels',
        'gramep --version',
        'needs: [wheels, test-wheels, sdist]',
    ):
        assert token in workflow
