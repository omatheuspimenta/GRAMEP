import importlib.util
from pathlib import Path

from typer.testing import CliRunner

from gramep.cli import app

runner = CliRunner()


def test_grid_search_removed():
    result = runner.invoke(
        app,
        [
            'grid-search',
            '--rpath',
            'x',
            '--spath',
            'y',
            '-minw',
            '5',
            '-maxw',
            '10',
            '-mins',
            '1',
            '-maxs',
            '3',
        ],
    )
    assert result.exit_code == 2
    assert '--word auto' in result.output


def test_grid_search_hidden():
    result = runner.invoke(app, ['--help'])
    assert result.exit_code == 0
    assert 'grid-search' not in result.output


def test_no_thefuzz():
    assert importlib.util.find_spec('gramep.grid_search') is None
    pyproject = Path(__file__).resolve().parents[2] / 'pyproject.toml'
    assert 'thefuzz' not in pyproject.read_text()
