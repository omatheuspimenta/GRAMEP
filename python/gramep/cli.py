import csv
import logging
import sys
from contextlib import contextmanager
from pathlib import Path

from rich.console import Console
from typer import Context, Exit, Option, Typer, echo
from typing_extensions import Annotated

from gramep import __version__
from gramep.classification import (
    MODEL_DIR,
    PREDICTIONS_FILE,
    UNASSIGNED,
    discover_classes,
)
from gramep.classification import predict as _predict_classes
from gramep.classification import prediction_warnings
from gramep.classification import train as _train
from gramep.config import (
    Ambiguous,
    Cut,
    Dictionary,
    Evaluate,
    Frequency,
    HotspotModelChoice,
    Objective,
    execute_configparser,
    parse_memory,
    resolve_word,
    run_config,
)
from gramep.errors import describe, fail, handle_errors
from gramep.evaluate import METRICS
from gramep.messages import Messages
from gramep.mutations import call_mutations_v2 as _call_mutations_v2
from gramep.mutations import get_exclusive_kmers as _get_exclusive_kmers
from gramep.mutations import (
    get_variants_intersection as _get_variants_intersection,
)
from gramep.naming import class_name

app = Typer(rich_markup_mode='rich')
console = Console()
message = Messages()


def show_version(flag):
    if flag:
        print(f'GRAMEP version: {__version__}')
        raise Exit(code=0)


def _refuse_existing(path: Path, force: bool) -> None:
    """Stop with exit code 2 if `path` exists and `force` is False."""
    if path.exists() and not force:
        fail(f'output already exists: {path}')


def _deprecated_alias(new_value, old_value, old_flag: str, new_flag: str):
    """Return the old option's value (with a warning) when it was given."""
    if old_value is None:
        return new_value
    echo(f'Warning: {old_flag} is deprecated; use {new_flag}.', err=True)
    return old_value


def _parse_word(word: str) -> int | str:
    """Parse --word as an integer or the literal 'auto'."""
    if word.lower() == 'auto':
        return 'auto'
    try:
        return int(word)
    except ValueError:
        fail(
            f'--word: {word!r} is not an integer or auto',
            hint='Use an integer from 3 to 64, or auto.',
        )


class _ProgressPrinter:
    """Write byte progress updates to stderr and terminate the line once."""

    def __init__(self) -> None:
        self._printed = False

    def __call__(self, bytes_done: int) -> None:
        mb = bytes_done / 1_000_000
        sys.stderr.write(f'\rReading sequences: {mb:.1f} MB')
        sys.stderr.flush()
        self._printed = True

    def close(self) -> None:
        if self._printed:
            sys.stderr.write('\n')
            sys.stderr.flush()
            self._printed = False


@contextmanager
def _quiet_logging(quiet: bool):
    """Temporarily raise logging levels to ERROR when `quiet` is True."""
    if not quiet:
        yield
        return
    root = logging.getLogger()
    rich_log = logging.getLogger('rich')
    prev_root = root.level
    prev_rich = rich_log.level
    root.setLevel(logging.ERROR)
    rich_log.setLevel(logging.ERROR)
    try:
        yield
    finally:
        root.setLevel(prev_root)
        rich_log.setLevel(prev_rich)


def _mutation_type_counts(tsv_path: Path) -> dict[str, int]:
    """Count SNP, INS, and DEL rows in `mutations.tsv`."""
    counts = {'SNP': 0, 'INS': 0, 'DEL': 0}
    with tsv_path.open(encoding='utf-8', newline='') as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            kind = row.get('type', '')
            if kind in counts:
                counts[kind] += 1
    return counts


def _summary_lines(
    result: dict, class_dir: Path, mutations: bool
) -> list[str]:
    """Format the end-of-run summary table for stdout."""
    rows: list[tuple[str, object]] = [
        ('Samples', result['n_samples']),
        ('k', result['k']),
        ('Threshold', result['threshold']),
        ('Informative', result['n_informative']),
        ('Exclusive', result['n_exclusive']),
    ]
    if mutations:
        counts = _mutation_type_counts(class_dir / 'mutations.tsv')
        rows.extend(
            [
                ('SNP', counts['SNP']),
                ('INS', counts['INS']),
                ('DEL', counts['DEL']),
            ]
        )
    rows.append(('Output', class_dir))
    return ['Summary', *(f'  {label:<12} {value}' for label, value in rows)]


@app.callback(invoke_without_command=True)
def main(
    ctx: Context,
    version: bool = Option(
        False,
        '--version',
        '-v',
        callback=show_version,
        is_eager=True,
        help='Show version and exit.',
    ),
):
    message = (
        'Welcome to GRAMEP! Type gramep --help to see the available commands.'
    )
    if ctx.invoked_subcommand:
        return
    console.print(message)


@app.command()
@handle_errors
def get_mutations(
    reference_path: Annotated[
        str,
        Option('--rpath', help='Path to reference sequence.'),
    ],
    sequence_path: Annotated[str, Option('--spath', help='Path to sequence.')],
    save_path: Annotated[
        str,
        Option('--save-path', help='Path to save results.'),
    ],
    step: Annotated[int, Option('--step', '-s', help='Step size.')],
    word: Annotated[
        str | None,
        Option(
            '--word',
            '-w',
            help=(
                'Word size (k): an integer, or auto. Default: 15 with the '
                'virus preset; required with the assembly preset.'
            ),
        ),
    ] = None,
    annotation_path: Annotated[
        str | None,
        Option(
            '--apath',
            help=(
                'Path to a GFF3 annotation; fills gene, feature_type and '
                'product.'
            ),
        ),
    ] = None,
    preset: Annotated[
        str | None,
        Option(
            '--preset',
            help=(
                'Parameter preset: virus (records are samples, stranded) '
                'or assembly (files are samples, canonical). Default: '
                'virus for a file, assembly for a directory.'
            ),
        ),
    ] = None,
    stranded: Annotated[
        bool | None,
        Option(
            '--stranded/--canonical',
            help=(
                'Count k-mers on the given strand only, or merge each '
                'k-mer with its reverse complement. Default: from the '
                'preset.'
            ),
        ),
    ] = None,
    frequency: Annotated[
        Frequency | None,
        Option(
            '--frequency',
            help=(
                'Count per k-mer: prevalence (samples that contain it) '
                'or total (all occurrences). Default: prevalence.'
            ),
        ),
    ] = None,
    cut: Annotated[
        Cut | None,
        Option(
            '--cut',
            help=(
                'Threshold method: multilevel (raise the maximum-entropy cut '
                'on large collections, never above half the samples) or '
                'classical (single cut, as in GRAMEP 1.x). Prevalence counts '
                'only. Default: multilevel.'
            ),
        ),
    ] = None,
    ambiguous: Annotated[
        Ambiguous | None,
        Option(
            '--ambiguous',
            help=(
                'Ambiguous bases: skip-kmer (skip the k-mers that hold '
                'one) or drop-sequence (drop the whole record). Default: '
                'skip-kmer.'
            ),
        ),
    ] = None,
    threads: Annotated[
        int | None,
        Option(
            '--threads',
            min=1,
            help='Worker threads. Default: all available cores.',
        ),
    ] = None,
    memory: Annotated[
        str | None,
        Option(
            '--memory',
            help=(
                'Memory budget such as 512M or 4G; above it, counts spill to '
                'disk under the save path. Default: no limit.'
            ),
        ),
    ] = None,
    window: Annotated[
        int | None,
        Option(
            '--window',
            help=(
                'Density window in bases (default: from the reference length).'
            ),
        ),
    ] = None,
    hotspot_model: Annotated[
        HotspotModelChoice,
        Option('--hotspot-model', help='Hotspot tests: both or poisson.'),
    ] = 'both',
    mode: Annotated[
        str | None,
        Option(
            '--mode',
            help='Deprecated and ignored: indels are always called.',
        ),
    ] = None,
    dictionary: Annotated[
        Dictionary,
        Option('--dictionary', '-d', help='Alphabet of the input sequences.'),
    ] = 'DNA',
    dictonary: Annotated[
        Dictionary | None,
        Option('--dictonary', hidden=True),
    ] = None,
    force: Annotated[
        bool, Option('--force', help='Overwrite existing results.')
    ] = False,
    no_interactive: Annotated[
        bool,
        Option(
            '--no-interactive',
            help='Embed static SVG figures in the report.',
        ),
    ] = False,
    quiet: Annotated[
        bool,
        Option('--quiet', '-q', help='Print only the summary table.'),
    ] = False,
):
    """
    Perform k-mers analysis and call mutations.
    """
    if preset is not None and preset not in ('virus', 'assembly'):
        fail(f"unknown preset '{preset}'")
    dictionary = _deprecated_alias(
        dictionary, dictonary, '--dictonary', '--dictionary'
    )
    if mode is not None:
        echo(
            'Warning: --mode is deprecated and ignored; '
            'indels are always called.',
            err=True,
        )
    memory_bytes = None
    if memory is not None:
        try:
            memory_bytes = parse_memory(memory)
        except ValueError as exc:
            fail(f'--memory: {exc}', hint='Give a size such as 512M or 4G.')
    parsed_word = None if word is None else _parse_word(word)
    if window is not None and window < 1:
        fail(
            '--window must be at least 1',
            hint='Use a window of at least 1 base.',
        )
    class_dir = Path(save_path) / class_name(sequence_path)
    _refuse_existing(class_dir, force)
    effective = preset or (
        'assembly' if Path(sequence_path).is_dir() else 'virus'
    )
    try:
        parsed_word = resolve_word(effective, parsed_word)
    except ValueError as exc:
        fail(str(exc), hint='Give an integer k with --word, or --word auto.')
    config = run_config(
        effective,
        parsed_word,
        step,
        stranded,
        frequency,
        ambiguous,
        threads=threads,
        memory_bytes=memory_bytes,
        window=window,
        hotspot_model=hotspot_model,
        cut=cut,
    )
    details = ', '.join(
        f'{key} {config[key]}'
        for key in ('strand', 'frequency', 'ambiguous', 'layout')
    )
    if not quiet:
        echo(f'Preset: {effective} ({details})')
    printer = None if quiet else _ProgressPrinter()
    try:
        with _quiet_logging(quiet):
            result = _call_mutations_v2(
                reference_path=reference_path,
                sequence_path=sequence_path,
                save_path=save_path,
                preset=effective,
                config=config,
                annotation_path=annotation_path,
                interactive=not no_interactive,
                progress=printer,
            )
    except (ValueError, OSError) as exc:
        message = describe(exc)
        if sequence_path not in message and reference_path not in message:
            message = f'{message} (input: {sequence_path})'
        fail(message)
    finally:
        if printer is not None:
            printer.close()
    if not quiet:
        if result.get('k_reason'):
            echo(f'k = {result["k"]} (auto: {result["k_reason"]})')
        for w in result.get('warnings', []):
            echo(f'Warning: {w}', err=True)
        echo(
            f'Mutations: {result["n_events"]} events, '
            f'{result["n_signals"]} structural signals, '
            f'{result["n_unplaced"]} unplaced runs'
        )
    for line in _summary_lines(result, class_dir, mutations=True):
        echo(line)


@app.command()
@handle_errors
def get_only_kmers(
    reference_path: Annotated[
        str,
        Option('--rpath', help='Path to reference sequence.'),
    ],
    sequence_path: Annotated[
        str, Option('--spath', help='Path to sequences.')
    ],
    step: Annotated[int, Option('--step', '-s', help='Step size.')],
    save_path: Annotated[
        str,
        Option('--save-path', help='Path to save results.'),
    ],
    word: Annotated[
        str | None,
        Option(
            '--word',
            '-w',
            help=(
                'Word size (k): an integer, or auto. Default: 15 with the '
                'virus preset; required with the assembly preset.'
            ),
        ),
    ] = None,
    preset: Annotated[
        str | None,
        Option(
            '--preset',
            help=(
                'Parameter preset: virus (records are samples, stranded) '
                'or assembly (files are samples, canonical). Default: '
                'virus for a file, assembly for a directory.'
            ),
        ),
    ] = None,
    stranded: Annotated[
        bool | None,
        Option(
            '--stranded/--canonical',
            help=(
                'Count k-mers on the given strand only, or merge each '
                'k-mer with its reverse complement. Default: from the '
                'preset.'
            ),
        ),
    ] = None,
    frequency: Annotated[
        Frequency | None,
        Option(
            '--frequency',
            help=(
                'Count per k-mer: prevalence (samples that contain it) '
                'or total (all occurrences). Default: prevalence.'
            ),
        ),
    ] = None,
    cut: Annotated[
        Cut | None,
        Option(
            '--cut',
            help=(
                'Threshold method: multilevel (raise the maximum-entropy cut '
                'on large collections, never above half the samples) or '
                'classical (single cut, as in GRAMEP 1.x). Prevalence counts '
                'only. Default: multilevel.'
            ),
        ),
    ] = None,
    ambiguous: Annotated[
        Ambiguous | None,
        Option(
            '--ambiguous',
            help=(
                'Ambiguous bases: skip-kmer (skip the k-mers that hold '
                'one) or drop-sequence (drop the whole record). Default: '
                'skip-kmer.'
            ),
        ),
    ] = None,
    threads: Annotated[
        int | None,
        Option(
            '--threads',
            min=1,
            help='Worker threads. Default: all available cores.',
        ),
    ] = None,
    memory: Annotated[
        str | None,
        Option(
            '--memory',
            help=(
                'Memory budget such as 512M or 4G; above it, counts spill to '
                'disk under the save path. Default: no limit.'
            ),
        ),
    ] = None,
    dictionary: Annotated[
        Dictionary,
        Option(
            '--dictionary',
            '-d',
            help=(
                'Alphabet of the input sequences (DNA and RNA are both read).'
            ),
        ),
    ] = 'DNA',
    dictonary: Annotated[
        Dictionary | None,
        Option('--dictonary', hidden=True),
    ] = None,
    chunk_size: Annotated[
        int,
        Option(
            '--chunk-size',
            help='Kept for compatibility; has no effect.',
        ),
    ] = 100,
    force: Annotated[
        bool, Option('--force', help='Overwrite existing results.')
    ] = False,
    quiet: Annotated[
        bool,
        Option('--quiet', '-q', help='Print only the summary table.'),
    ] = False,
):
    """
    Get only  exclusive k-mers.
    """
    if preset is not None and preset not in ('virus', 'assembly'):
        fail(f"unknown preset '{preset}'")
    dictionary = _deprecated_alias(
        dictionary, dictonary, '--dictonary', '--dictionary'
    )
    memory_bytes = None
    if memory is not None:
        try:
            memory_bytes = parse_memory(memory)
        except ValueError as exc:
            fail(f'--memory: {exc}', hint='Give a size such as 512M or 4G.')
    parsed_word = None if word is None else _parse_word(word)
    class_dir = Path(save_path) / class_name(sequence_path)
    _refuse_existing(class_dir, force)
    effective = preset or (
        'assembly' if Path(sequence_path).is_dir() else 'virus'
    )
    try:
        parsed_word = resolve_word(effective, parsed_word)
    except ValueError as exc:
        fail(str(exc), hint='Give an integer k with --word, or --word auto.')
    config = run_config(
        effective,
        parsed_word,
        step,
        stranded,
        frequency,
        ambiguous,
        threads=threads,
        memory_bytes=memory_bytes,
        cut=cut,
    )
    details = ', '.join(
        f'{key} {config[key]}'
        for key in ('strand', 'frequency', 'ambiguous', 'layout')
    )
    if not quiet:
        echo(f'Preset: {effective} ({details})')
    printer = None if quiet else _ProgressPrinter()
    try:
        with _quiet_logging(quiet):
            result = _get_exclusive_kmers(
                reference_path=reference_path,
                sequence_path=sequence_path,
                save_path=save_path,
                preset=effective,
                config=config,
                progress=printer,
            )
    except (ValueError, OSError) as exc:
        message = describe(exc)
        if sequence_path not in message and reference_path not in message:
            message = f'{message} (input: {sequence_path})'
        fail(message)
    finally:
        if printer is not None:
            printer.close()
    if not quiet:
        if result.get('k_reason'):
            echo(f'k = {result["k"]} (auto: {result["k_reason"]})')
        for w in result.get('warnings', []):
            echo(f'Warning: {w}', err=True)
    for line in _summary_lines(result, class_dir, mutations=False):
        echo(line)


@app.command()
@handle_errors
def get_intersection(
    save_path: Annotated[
        str,
        Option(
            '--save-path',
            help=(
                'Folder where the results obtained through the '
                'get-mutations subcommand were saved.'
            ),
        ),
    ],
    selection: Annotated[
        str,
        Option(
            '--selection',
            '-selection',
            help=(
                'Select intersection type. To specify the variants for '
                "intersection, provide them separated by '-'. "
                "For example: 'variant1-variant2-variant3'."
            ),
        ),
    ] = 'ALL',
    intersection_seletion: Annotated[
        str | None,
        Option('--intersection-seletion', hidden=True),
    ] = None,
    force: Annotated[
        bool, Option('--force', help='Overwrite existing results.')
    ] = False,
):
    """
    Get intersection between variants.
    """
    selection = _deprecated_alias(
        selection,
        intersection_seletion,
        '--intersection-seletion',
        '--selection',
    )
    _refuse_existing(Path(save_path) / 'intersections.tsv', force)
    _get_variants_intersection(
        save_path=save_path, intersection_seletion=selection
    )


@app.command()
@handle_errors
def classify(
    dir_path: Annotated[
        str,
        Option(
            '--dir-path',
            '-dpath',
            help=(
                'Directory with one FASTA file per class; '
                'the class is the file name.'
            ),
        ),
    ],
    reference_path: Annotated[
        str,
        Option(
            '--reference-path',
            '-rpath',
            help=(
                'Reference sequence; k-mers found in it are not used as '
                'features.'
            ),
        ),
    ],
    save_path: Annotated[
        str,
        Option(
            '--save-path',
            help='Path to save the model and the evaluation.',
        ),
    ],
    word: Annotated[
        int,
        Option('--word', '-w', help='Word size (k).'),
    ],
    stranded: Annotated[
        bool | None,
        Option(
            '--stranded/--canonical',
            help=(
                'Count k-mers on the given strand only, or merge each '
                'k-mer with its reverse complement. Default: from the '
                'preset.'
            ),
        ),
    ] = None,
    frequency: Annotated[
        Frequency | None,
        Option(
            '--frequency',
            help=(
                'Count per k-mer: prevalence (samples that contain it) '
                'or total (all occurrences). Default: prevalence.'
            ),
        ),
    ] = None,
    ambiguous: Annotated[
        Ambiguous | None,
        Option(
            '--ambiguous',
            help=(
                'Ambiguous bases: skip-kmer (skip the k-mers that hold '
                'one) or drop-sequence (drop the whole record). Default: '
                'skip-kmer.'
            ),
        ),
    ] = None,
    threads: Annotated[
        int | None,
        Option(
            '--threads',
            min=1,
            help='Worker threads. Default: all available cores.',
        ),
    ] = None,
    evaluate: Annotated[
        Evaluate,
        Option(
            '--evaluate',
            help=(
                'Model evaluation: cv (cross-validation with k-mer '
                'selection inside each fold) or none.'
            ),
        ),
    ] = 'cv',
    folds: Annotated[
        int,
        Option(
            '--folds',
            min=2,
            help='Number of cross-validation folds.',
        ),
    ] = 5,
    seed: Annotated[
        int,
        Option(
            '--seed',
            help='Random seed for the folds and the forest.',
        ),
    ] = 0,
    force: Annotated[
        bool,
        Option('--force', help='Overwrite existing results.'),
    ] = False,
):
    """Train a classifier on exclusive k-mers of each class."""
    _refuse_existing(Path(save_path) / MODEL_DIR, force)
    classes = discover_classes(dir_path)
    config = run_config(
        'virus', word, 1, stranded, frequency, ambiguous, threads=threads
    )
    result = _train(
        classes,
        reference_path,
        config,
        save_path,
        evaluate_mode=evaluate,
        folds=folds,
        seed=seed,
    )
    echo('Summary')
    echo(f'  {"Classes":<12} {", ".join(result.classes)}')
    echo(f'  {"Samples":<12} {result.n_samples}')
    echo(f'  {"Features":<12} {result.n_features}')
    if result.evaluation is not None:
        for metric in METRICS:
            mean = result.evaluation.mean[metric]
            std = result.evaluation.std[metric]
            echo(f'  {metric:<12} mean {mean:.6f}, sd {std:.6f}')
    echo(f'  {"Model":<12} {result.model_dir}')
    message.info_done()


@app.command()
@handle_errors
def predict(
    model: Annotated[
        str,
        Option(
            '--model',
            help='Model directory written by classify (<save-path>/model).',
        ),
    ],
    predict_seq_path: Annotated[
        str,
        Option(
            '--predict-seq-path',
            '-pseqpath',
            help='FASTA file with the sequences to classify.',
        ),
    ],
    save_path: Annotated[
        str,
        Option('--save-path', help='Path to save predictions.tsv.'),
    ],
    force: Annotated[
        bool,
        Option('--force', help='Overwrite existing results.'),
    ] = False,
):
    """Predict classes of new sequences with a trained model."""
    _refuse_existing(Path(save_path) / PREDICTIONS_FILE, force)
    result = _predict_classes(model, predict_seq_path, save_path)
    for w in prediction_warnings(result):
        echo(f'Warning: {w}', err=True)
    assigned = sum(
        1 for p in result.predictions if p.predicted_class != UNASSIGNED
    )
    unassigned = len(result.predictions) - assigned
    echo('Summary')
    echo(f'  {"Samples":<12} {len(result.predictions)}')
    echo(f'  {"Assigned":<12} {assigned}')
    echo(f'  {"Unassigned":<12} {unassigned}')
    echo(f'  {"Output":<12} {result.output}')
    message.info_done()


@app.command()
@handle_errors
def from_configfile(
    objetive: Annotated[
        Objective,
        Option(
            '--objective',
            '-o',
            help=(
                'Objective. Options: get-mutations, get-intersection, '
                'classify, predict.'
            ),
        ),
    ],
    config_file: Annotated[
        str,
        Option(
            '--config-file',
            '-c',
            help='Path to config file.',
        ),
    ],
):
    """
    Execute GRAMEP from a config file.
    """
    execute_configparser(objective=objetive, config_file=config_file)


@app.command(
    'grid-search',
    hidden=True,
    context_settings={
        'allow_extra_args': True,
        'ignore_unknown_options': True,
    },
)
@handle_errors
def grid_search(ctx: Context):
    """Removed: use --word auto."""
    fail(
        'grid-search was removed',
        hint='Use --word auto with get-only-kmers or get-mutations.',
    )
