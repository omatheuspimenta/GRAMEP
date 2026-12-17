"""
analysis
========================

This module computes mutation intersections across classes.

Contents:
    * mutation_intersections: Compute mutation intersections across classes.
"""

import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from matplotlib import pyplot as plt
from upsetplot import from_contents, plot

from gramep.messages import Messages

message = Messages()
"""
Set the Message class for logging.
"""


def _read_mutations(
    path: Path, sort_keys: dict[str, tuple[str, int, str, str]]
) -> set[str]:
    """Read mutation labels from a mutations.tsv file."""
    labels: set[str] = set()
    with path.open('r', encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            key = (row['contig'], int(row['pos']), row['ref'], row['alt'])
            label = f'{key[0]}:{key[1]}{key[2]}>{key[3]}'
            sort_keys[label] = key
            labels.add(label)
    return labels


def mutation_intersections(
    save_path: str, selection: str = 'ALL'
) -> dict[str, list[str]]:
    """
    Compute mutation intersections across class folders.

    Reads ``mutations.tsv`` from each class directory under ``save_path``,
    writes ``intersections.tsv`` and ``intersections.png``, and returns the
    non-empty intersections sorted by ``(n_classes, key)``.

    Args:
        save_path (str): Directory containing per-class mutation folders.
        selection (str, optional): ``'ALL'`` for all non-empty subsets of at
            least two classes, or class names joined by ``'-'``.

    Returns:
        dict[str, list[str]]: Mapping from class combination to sorted labels.
    """
    root = Path(save_path)
    classes = sorted(
        p.name
        for p in root.iterdir()
        if p.is_dir() and (p / 'mutations.tsv').is_file()
    )
    if len(classes) < 2:
        raise ValueError(
            'at least two class folders with mutations.tsv are needed '
            f'in {save_path}'
        )

    sort_keys: dict[str, tuple[str, int, str, str]] = {}
    if selection == 'ALL':
        involved = classes
        class_sets = {
            name: _read_mutations(root / name / 'mutations.tsv', sort_keys)
            for name in involved
        }
        label_classes: dict[str, list[int]] = defaultdict(list)
        for idx, name in enumerate(involved):
            for label in class_sets[name]:
                label_classes[label].append(idx)
        groups: dict[frozenset[int], list[str]] = defaultdict(list)
        for label, idxs in label_classes.items():
            if len(idxs) >= 2:
                groups[frozenset(idxs)].append(label)
        raw_results: dict[tuple[int, ...], set[str]] = defaultdict(set)
        for fs, labels in groups.items():
            sorted_idxs = sorted(fs)
            for size in range(2, len(sorted_idxs) + 1):
                for sub in combinations(sorted_idxs, size):
                    raw_results[sub].update(labels)
        keyed = [
            (len(sub), '-'.join(involved[i] for i in sub), labels)
            for sub, labels in raw_results.items()
            if labels
        ]
        keyed.sort(key=lambda item: (item[0], item[1]))
        result = {
            key: sorted(labels, key=sort_keys.__getitem__)
            for _, key, labels in keyed
        }
    else:
        involved = selection.split('-')
        known = set(classes)
        for name in involved:
            if name not in known:
                raise ValueError(
                    f'unknown class {name}; available: {", ".join(classes)}'
                )
        if len(involved) < 2 or len(set(involved)) != len(involved):
            raise ValueError(
                f'select at least two different classes: {selection}'
            )
        class_sets = {
            name: _read_mutations(root / name / 'mutations.tsv', sort_keys)
            for name in involved
        }
        common = set.intersection(*(class_sets[name] for name in involved))
        result = (
            {selection: sorted(common, key=sort_keys.__getitem__)}
            if common
            else {}
        )

    tsv_path = root / 'intersections.tsv'
    with tsv_path.open('w', encoding='utf-8', newline='\n') as handle:
        handle.write('classes\tn\tmutations\n')
        for key, labels in result.items():
            handle.write(f'{key}\t{len(labels)}\t{",".join(labels)}\n')

    sets = {name: class_sets[name] for name in involved}
    if any(sets.values()):
        plot(from_contents(sets))
        plt.savefig(root / 'intersections.png')
        plt.close('all')

    message.info_intersections_saved(str(tsv_path))
    return result
