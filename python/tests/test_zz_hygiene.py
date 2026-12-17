import subprocess
from pathlib import Path


def test_suite_leaves_repo_clean():
    root = Path(__file__).resolve().parents[2]
    result = subprocess.run(
        ['git', 'status', '--porcelain'],
        cwd=root,
        capture_output=True,
        text=True,
        check=True,
    )
    changed = [
        line
        for line in result.stdout.splitlines()
        if not line.startswith('??')
    ]
    assert changed == []
