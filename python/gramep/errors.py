import functools
import re
from typing import NoReturn

import typer

ISSUES_URL = 'https://github.com/omatheuspimenta/GRAMEP/issues'
DEFAULT_HINT = 'Run the command with --help to check its options.'

_HINT_RULES: tuple[tuple[re.Pattern[str], str], ...] = (
    (
        re.compile(r'^cannot read '),
        'Check that the path exists and that the file can be read.',
    ),
    (
        re.compile(r'^input file .* is empty$'),
        'Give a FASTA file with at least one sequence.',
    ),
    (
        re.compile(r' is not a FASTA file'),
        'GRAMEP reads FASTA files, plain or gzip-compressed.',
    ),
    (
        re.compile(r'^invalid k-mer size'),
        'Use --word with a value from 3 to 64, or --word auto.',
    ),
    (
        re.compile(r'shorter than k = '),
        'Use a smaller --word or remove the short sequences.',
    ),
    (
        re.compile(r'^no samples were found'),
        'Check that the sample path holds FASTA records or files.',
    ),
    (
        re.compile(r'has too few samples'),
        'Each class needs at least two samples.',
    ),
    (re.compile(r'is not supported by get-mutations'), 'Use --step 1.'),
    (
        re.compile(r'^unknown sample id'),
        'Check the sample ids against the FASTA headers or file names.',
    ),
    (
        re.compile(r'^output already exists'),
        'Use --force to overwrite it, or choose another --save-path.',
    ),
    (
        re.compile(r'^unknown preset'),
        'Use --preset virus or --preset assembly.',
    ),
)


def describe(exc: BaseException) -> str:
    text = str(exc)
    if isinstance(exc, OSError) and exc.filename is not None:
        if not text or text.startswith('[Errno '):
            reason = exc.strerror or 'I/O error'
            return f'cannot read {exc.filename}: {reason}'
    return text


def hint_for(message: str) -> str:
    """Return the first matching hint for `message`, or `DEFAULT_HINT`."""
    for pattern, hint in _HINT_RULES:
        if pattern.search(message):
            return hint
    return DEFAULT_HINT


def fail(message: str, hint: str | None = None, code: int = 2) -> NoReturn:
    """Emit Error/Hint lines to stderr and exit with `code`."""
    typer.echo(f'Error: {message}', err=True)
    typer.echo(f'Hint: {hint or hint_for(message)}', err=True)
    raise typer.Exit(code=code)


def unexpected(exc: BaseException) -> NoReturn:
    """Report an unexpected exception with exit code 1 and the issue URL."""
    fail(
        f'unexpected failure: {type(exc).__name__}: {exc}',
        (
            'This is a bug in GRAMEP; please report it with the command '
            f'you ran at {ISSUES_URL}'
        ),
        code=1,
    )


def handle_errors(func):
    """Wrap a Typer command to emit Error/Hint lines without traceback."""

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except typer.Exit, typer.Abort, KeyboardInterrupt, SystemExit:
            raise
        except (ValueError, OSError) as exc:
            fail(describe(exc))
        except Exception as exc:
            unexpected(exc)

    return wrapper
