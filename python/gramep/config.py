import re
from configparser import ConfigParser
from pathlib import Path
from typing import Literal, get_args

import typer

from gramep.classification import (
    discover_classes,
    predict,
    prediction_warnings,
    train,
)
from gramep.messages import Messages
from gramep.mutations import call_mutations_v2, get_variants_intersection

Dictionary = Literal['DNA', 'RNA', 'ALL']
Objective = Literal['get-mutations', 'get-intersection', 'classify', 'predict']
OBJECTIVES = get_args(Objective)
Preset = Literal['virus', 'assembly']
Frequency = Literal['prevalence', 'total']
Cut = Literal['multilevel', 'classical']
Evaluate = Literal['cv', 'none']
Ambiguous = Literal['skip-kmer', 'drop-sequence']
HotspotModelChoice = Literal['both', 'poisson']

_PRESET_DEFAULTS: dict[Preset, tuple[str, str]] = {
    'virus': ('stranded', 'records-are-samples'),
    'assembly': ('canonical', 'files-are-samples'),
}

DEFAULT_WORD: dict[Preset, int | None] = {'virus': 15, 'assembly': None}


def resolve_word(preset: Preset, word: int | str | None) -> int | str:
    """`word` if given, else the preset's default k."""
    if word is not None:
        return word
    default = DEFAULT_WORD[preset]
    if default is None:
        raise ValueError(f'--word is required with the {preset} preset')
    return default


_MEMORY_UNITS = {'': 1, 'K': 2**10, 'M': 2**20, 'G': 2**30, 'T': 2**40}


def parse_memory(text: str) -> int:
    """Bytes in a memory size such as 512M, 2G or 1024 (binary units)."""
    match = re.fullmatch(
        r'(\d+)([KMGT]?)B?', text.strip(), flags=re.IGNORECASE
    )
    if match is None:
        raise ValueError(
            f'invalid memory size {text!r}; use a whole number with an '
            'optional K, M, G or T suffix, such as 512M'
        )
    value = int(match[1]) * _MEMORY_UNITS[match[2].upper()]
    if value == 0:
        raise ValueError(f'memory size {text!r} must be greater than zero')
    return value


def run_config(
    preset: Preset,
    word: int | str,
    step: int,
    stranded: bool | None = None,
    frequency: Frequency | None = None,
    ambiguous: Ambiguous | None = None,
    threads: int | None = None,
    memory_bytes: int | None = None,
    window: int | None = None,
    hotspot_model: str | None = None,
    cut: Cut | None = None,
) -> dict:
    """Run parameters of the new core for `preset`, with overrides."""
    default_strand, layout = _PRESET_DEFAULTS[preset]
    if stranded is not None:
        strand = 'stranded' if stranded else 'canonical'
    else:
        strand = default_strand
    cfg: dict = {
        'k': 'auto' if word == 'auto' else {'fixed': word},
        'step': step,
        'strand': strand,
        'frequency': frequency if frequency is not None else 'prevalence',
        'cut': cut if cut is not None else 'multilevel',
        'ambiguous': ambiguous if ambiguous is not None else 'skip-kmer',
        'layout': layout,
        'threads': threads,
        'memory_bytes': memory_bytes,
        'seed': 0,
    }
    if window is not None:
        cfg['window'] = window
    if hotspot_model is not None:
        cfg['hotspot_model'] = hotspot_model
    return cfg


def execute_configparser(objective: str, config_file: str):
    """
    Execute a ConfigParser to read configuration settings.

    This function uses the ConfigParser library to read configuration settings from
    the specified config file.

    Args:
        objective (str): A description of the objective of the configuration settings.
        config_file (str): The path to the configuration file to be read.

    """

    config_parser = ConfigParser()
    parameters_file = config_file
    config_parser.read(parameters_file)

    match objective:
        case 'get-mutations':
            reference_path = str(
                config_parser.get('mutations', 'reference_path')
            )
            sequence_path = str(
                config_parser.get('mutations', 'sequence_path')
            )
            save_path = str(config_parser.get('mutations', 'save_path'))
            word = config_parser.getint('mutations', 'word', fallback=None)
            step = config_parser.getint('mutations', 'step')
            annotation_path = config_parser.get(
                'mutations', 'annotation_path', fallback=''
            )
            cut = config_parser.get('mutations', 'cut', fallback='multilevel')
            if cut not in ('multilevel', 'classical'):
                raise ValueError(
                    f"Invalid cut '{cut}' in section [mutations]; "
                    'use multilevel or classical.'
                )
            preset = 'assembly' if Path(sequence_path).is_dir() else 'virus'
            config = run_config(
                preset,
                resolve_word(preset, word),
                step,
                None,
                None,
                None,
                cut=cut,
            )
            call_mutations_v2(
                reference_path=reference_path,
                sequence_path=sequence_path,
                save_path=save_path,
                preset=preset,
                config=config,
                annotation_path=annotation_path or None,
            )
        case 'get-intersection':
            save_path = str(config_parser.get('intersection', 'save_path'))
            intersection_seletion = str(
                config_parser.get('intersection', 'intersection_seletion')
            )

            get_variants_intersection(
                save_path=save_path,
                intersection_seletion=intersection_seletion,
            )
        case 'classify':
            dir_path = str(config_parser.get('classify', 'dir_path'))
            reference_path = str(
                config_parser.get('classify', 'reference_path')
            )
            save_path = str(config_parser.get('classify', 'save_path'))
            word = config_parser.getint('classify', 'word')
            evaluate = str(
                config_parser.get('classify', 'evaluate', fallback='cv')
            )
            if evaluate not in ('cv', 'none'):
                raise ValueError(
                    f"Invalid evaluate '{evaluate}' in section [classify]; "
                    'use cv or none.'
                )
            folds = config_parser.getint('classify', 'folds', fallback=5)
            seed = config_parser.getint('classify', 'seed', fallback=0)
            classes = discover_classes(dir_path)
            config = run_config('virus', word, 1, None, None, None)
            train(
                classes,
                reference_path,
                config,
                save_path,
                evaluate_mode=evaluate,
                folds=folds,
                seed=seed,
            )
            Messages().info_done()
        case 'predict':
            model = str(config_parser.get('predict', 'model'))
            predict_seq_path = str(
                config_parser.get('predict', 'predict_seq_path')
            )
            save_path = str(config_parser.get('predict', 'save_path'))
            result = predict(model, predict_seq_path, save_path)
            for w in prediction_warnings(result):
                typer.echo(f'Warning: {w}', err=True)
            Messages().info_done()
        case _:
            raise ValueError(
                f"Unknown objective '{objective}'; "
                f'use one of: {", ".join(OBJECTIVES)}.'
            )
