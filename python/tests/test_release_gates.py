import json
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
RELEASE_GATES = ROOT / 'tools' / 'release_gates.sh'
BENCH = ROOT / 'tools' / 'bench.sh'
BUILD_V1 = ROOT / 'tools' / 'build_v1.sh'
TEST_COUNTS = ROOT / 'benchmarks' / 'test_counts.json'


@pytest.mark.parametrize('script', [RELEASE_GATES, BENCH, BUILD_V1])
def test_shell_syntax(script: Path) -> None:
    cmd = ['bash', '-n', str(script)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


def test_release_gates_executable() -> None:
    assert os.access(RELEASE_GATES, os.X_OK)


def test_release_gates_help() -> None:
    cmd = [str(RELEASE_GATES), '--help']
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    for gate in ('R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7'):
        assert gate in res.stdout


@pytest.mark.parametrize('args', [['--bogus'], ['--runs', '0']])
def test_release_gates_bad_args(args: list[str]) -> None:
    cmd = [str(RELEASE_GATES), *args]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 2


def test_test_counts_json() -> None:
    data = json.loads(TEST_COUNTS.read_text(encoding='utf-8'))
    for key in ('cargo', 'pytest'):
        val = data[key]
        assert isinstance(val, int) and not isinstance(val, bool)
        assert val > 0


def test_build_v1_usage() -> None:
    res = subprocess.run(
        ['bash', str(BUILD_V1)], capture_output=True, text=True
    )
    assert res.returncode == 2
    assert 'usage:' in res.stderr
