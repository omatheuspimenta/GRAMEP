#!/usr/bin/env bash
# Build GRAMEP 1.3.0 from the v1.3.0 git tag into DIR/venv and print the
# executable path on stdout.
#
# Usage: tools/build_v1.sh DIR
# Requirements: git (with the v1.3.0 tag), uv, a Rust toolchain.
# Outputs: prints the executable path (DIR/venv/bin/gramep) on stdout;
#          all build output goes to stderr.

set -euo pipefail

if [[ $# -ne 1 ]] || [[ -z "$1" ]]; then
    echo "usage: tools/build_v1.sh DIR" >&2
    exit 2
fi

root=$(git rev-parse --show-toplevel)
mkdir -p "$1"
dir=$(cd "$1" && pwd)
exe="$dir/venv/bin/gramep"

if [[ -x "$exe" ]] && "$exe" --version 2>/dev/null | grep -qx "GRAMEP version: 1.3.0"; then
    echo "$exe"
    exit 0
fi

rm -rf "$dir/src"
mkdir -p "$dir/src"
git -C "$root" archive v1.3.0 | tar -x -C "$dir/src" >&2
uv venv -q --clear --python 3.14 "$dir/venv" >&2
uv pip install -q --python "$dir/venv/bin/python" "$dir/src" >&2

echo "$exe"
