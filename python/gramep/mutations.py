"""mutations module.

This module contains the functions used to get the mutates from sequences using
the maximum entropy principle.

Contents:
    * get_exclusive_kmers: Select exclusive k-mers with the new core.
    * call_mutations_v2: Call mutations with the anchor-based caller.
    * get_variants_intersection: Get the intersection of variants.
"""

from json import dumps
from pathlib import Path

from gramep.aa_change import add_aa_column
from gramep.analysis import mutation_intersections
from gramep.messages import Messages
from gramep.naming import class_name
from gramep.plots import plot_class
from gramep.report import build_report
from gramep.utilrs import call_mutations, exclusive_kmers

message = Messages()
"""
Set the Message class for logging.
"""


def get_exclusive_kmers(
    reference_path: str,
    sequence_path: str,
    save_path: str,
    preset: str,
    config: dict,
    progress=None,
) -> dict:
    """Select exclusive k-mers with the new core and write its tables."""
    message.info_start_objetive('get-only-kmers method')
    kind = 'directory' if Path(sequence_path).is_dir() else 'file'
    try:
        result = exclusive_kmers(
            reference_path,
            (kind, sequence_path),
            dumps(config),
            save_path,
            preset,
            progress=progress,
        )
    finally:
        close = getattr(progress, 'close', None)
        if close is not None:
            close()
    message.info_founded_exclusive_kmers(result['n_exclusive'])
    message.info_done()
    return result


def call_mutations_v2(
    reference_path: str,
    sequence_path: str,
    save_path: str,
    preset: str,
    config: dict,
    annotation_path: str | None = None,
    interactive: bool = True,
    progress=None,
) -> dict:
    """Call mutations with the anchor-based caller and write its tables."""
    message.info_start_objetive('get-mutations method')
    kind = 'directory' if Path(sequence_path).is_dir() else 'file'
    try:
        result = call_mutations(
            reference_path,
            (kind, sequence_path),
            dumps(config),
            save_path,
            preset,
            annotation_path,
            progress=progress,
        )
    finally:
        close = getattr(progress, 'close', None)
        if close is not None:
            close()
    class_dir = Path(save_path) / class_name(sequence_path)
    add_aa_column(class_dir, reference_path, annotation_path)
    plot_class(class_dir, annotation_path)
    build_report(class_dir, interactive=interactive)
    message.info_founded_exclusive_kmers(result['n_exclusive'])
    message.info_done()
    return result


def get_variants_intersection(
    save_path: str, intersection_seletion: str = 'ALL'
) -> dict[str, list[str]]:
    """
    Get variants intersection based on selection criteria.

    Reads ``mutations.tsv`` from each class directory under ``save_path``,
    writes ``intersections.tsv`` and ``intersections.png``, and returns the
    non-empty intersections.

    Args:
        save_path (str): The path to the directory containing data to process.
        intersection_seletion (str, optional): The selection criteria for
            variants intersection. Options: 'ALL' (default).

    Returns:
        dict[str, list[str]]: A dictionary mapping class combinations to
            sorted mutation labels.
    """

    message.info_start_objetive('get_variants_intersection method')
    variants_intersections = mutation_intersections(
        save_path, intersection_seletion
    )
    message.info_done()
    return variants_intersections
