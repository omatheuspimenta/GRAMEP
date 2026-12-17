"""Read and write GRAMEP skops model directories."""

import json
from dataclasses import dataclass
from pathlib import Path

import skops.io
from sklearn.ensemble import RandomForestClassifier

MODEL_FORMAT = 'gramep-model/1'
KMERS_FILE = 'kmers.txt'
MODEL_FILE = 'model.skops'
METADATA_FILE = 'metadata.json'
# skops 0.16 flags Tree on every RandomForest; trust only that type.
TRUSTED_TYPES = ('sklearn.tree._tree.Tree',)


@dataclass(frozen=True)
class ModelBundle:
    """Loaded classifier, feature k-mers and model metadata."""

    classifier: RandomForestClassifier
    kmers: list[str]
    metadata: dict


def write_model_dir(
    directory: Path,
    classifier: RandomForestClassifier,
    kmers: list[str],
    metadata: dict,
) -> None:
    """Write `kmers.txt`, `model.skops` and `metadata.json` to `directory`."""
    directory.mkdir(parents=True, exist_ok=True)
    kmers_text = ''.join(f'{kmer}\n' for kmer in kmers)
    with (directory / KMERS_FILE).open(
        'w', encoding='utf-8', newline='\n'
    ) as f:
        f.write(kmers_text)
    skops.io.dump(classifier, directory / MODEL_FILE)
    meta_text = json.dumps(metadata, indent=2, sort_keys=True) + '\n'
    with (directory / METADATA_FILE).open(
        'w', encoding='utf-8', newline='\n'
    ) as f:
        f.write(meta_text)


def read_model_dir(directory: Path) -> ModelBundle:
    """Validate and load a GRAMEP model directory."""
    for name in (KMERS_FILE, MODEL_FILE, METADATA_FILE):
        if not (directory / name).is_file():
            raise ValueError(
                f'{directory} is not a GRAMEP model directory: '
                f'{name} is missing'
            )

    metadata = json.loads(
        (directory / METADATA_FILE).read_text(encoding='utf-8')
    )
    fmt = metadata.get('format')
    if fmt != MODEL_FORMAT:
        raise ValueError(
            f'{directory}: unsupported model format {fmt!r}; '
            f'expected {MODEL_FORMAT!r}'
        )

    kmers = (directory / KMERS_FILE).read_text(encoding='utf-8').splitlines()
    n_features = metadata['n_features']
    if len(kmers) != n_features:
        raise ValueError(
            f'{directory} is inconsistent: kmers.txt has {len(kmers)} k-mers, '
            f'metadata.json says {n_features}'
        )

    k = metadata['k']
    for kmer in kmers:
        if len(kmer) != k:
            raise ValueError(
                f'{directory} is inconsistent: k-mer {kmer!r} has length '
                f'{len(kmer)}, but k = {k}'
            )

    model_path = directory / MODEL_FILE
    found = skops.io.get_untrusted_types(file=model_path)
    extra = sorted(set(found) - set(TRUSTED_TYPES))
    if extra:
        raise ValueError(
            f'{model_path} contains types GRAMEP does not load: '
            f'{", ".join(extra)}'
        )

    classifier = skops.io.load(model_path, trusted=list(TRUSTED_TYPES))
    return ModelBundle(classifier, kmers, metadata)
