"""Sample and class names derived from file paths."""

import os
from pathlib import Path

COMPRESSION_SUFFIXES = ('.gz', '.bz2', '.xz', '.zst')
SEQUENCE_SUFFIXES = ('.fasta', '.fa', '.fna', '.fas')


def _strip_one(name: str, suffixes: tuple[str, ...]) -> str:
    """Remove the first matching suffix (case-insensitive), if any."""
    lower = name.lower()
    for suffix in suffixes:
        if lower.endswith(suffix):
            return name[: len(name) - len(suffix)]
    return name


def class_name(path: str | Path) -> str:
    """Name of a sample or class from its file path.

    Take the file name; strip one compression suffix among
    COMPRESSION_SUFFIXES; then strip one sequence suffix among
    SEQUENCE_SUFFIXES (both case-insensitive); the rest is the name.
    """
    name = Path(path).name
    name = _strip_one(name, COMPRESSION_SUFFIXES)
    return _strip_one(name, SEQUENCE_SUFFIXES)


def discover_sequence_files(dir_path: str | Path) -> list[str]:
    """Uncompressed sequence files directly inside `dir_path`.

    Regular files whose name ends (case-insensitive) with one of
    SEQUENCE_SUFFIXES, sorted by file name, returned as
    os.path.join(str(dir_path), name). Compressed files are not returned.
    """
    base = str(dir_path)
    names = sorted(
        entry.name
        for entry in os.scandir(base)
        if entry.is_file() and entry.name.lower().endswith(SEQUENCE_SUFFIXES)
    )
    return [os.path.join(base, name) for name in names]
