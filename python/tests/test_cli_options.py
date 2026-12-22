import json
import re
import shutil

import pytest
import typer.main
from typer.testing import CliRunner

from gramep.cli import app
from gramep.config import resolve_word, run_config
from gramep.mutations import call_mutations_v2

runner = CliRunner()

SYN_REF = 'tests/data/syn_snp/reference.fasta'
SYN_VAR = 'tests/data/syn_snp/variant.fasta'
REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'
VOCS = 'data/VOCs/'


def _only_kmers(save: str, *extra: str) -> list[str]:
    return [
        'get-only-kmers',
        '--rpath',
        SYN_REF,
        '--spath',
        SYN_VAR,
        '-w',
        '15',
        '-s',
        '1',
        '--save-path',
        save,
        *extra,
    ]


def test_dictionary_alias(tmp_path):
    res_new = runner.invoke(
        app, _only_kmers(str(tmp_path / 'new'), '--dictionary', 'DNA')
    )
    assert res_new.exit_code == 0
    assert 'deprecated' not in res_new.output

    res_old = runner.invoke(
        app, _only_kmers(str(tmp_path / 'old'), '--dictonary', 'DNA')
    )
    assert res_old.exit_code == 0
    assert 'deprecated' in res_old.output


def test_selection_alias(tmp_path):
    for name in ('Alpha.fasta', 'Beta.fasta'):
        call_mutations_v2(
            reference_path=REF_PATH,
            sequence_path=VOCS + name,
            save_path=str(tmp_path),
            preset='virus',
            config=run_config('virus', 10, 1, None, None, None),
        )

    res_new = runner.invoke(
        app,
        [
            'get-intersection',
            '--save-path',
            str(tmp_path),
            '--selection',
            'Alpha-Beta',
        ],
    )
    assert res_new.exit_code == 0
    assert 'deprecated' not in res_new.output

    res_old = runner.invoke(
        app,
        [
            'get-intersection',
            '--save-path',
            str(tmp_path),
            '--intersection-seletion',
            'Alpha-Beta',
            '--force',
        ],
    )
    assert res_old.exit_code == 0
    assert 'deprecated' in res_old.output


def test_invalid_dictionary_rejected(tmp_path):
    res = runner.invoke(
        app, _only_kmers(str(tmp_path), '--dictionary', 'ACTG')
    )
    assert res.exit_code == 2
    for choice in ('DNA', 'RNA', 'ALL'):
        assert choice in res.output


def test_config_classify(tmp_path):
    classes_dir = tmp_path / 'classes'
    classes_dir.mkdir()
    for name in ('X.fasta', 'Y.fasta'):
        shutil.copy(f'tests/data/syn_classes/{name}', classes_dir / name)
    ini_path = tmp_path / 'c.ini'
    ini_path.write_text(
        '[classify]\n'
        f'dir_path = {classes_dir}\n'
        'reference_path = tests/data/syn_classes/reference.fasta\n'
        'word = 15\n'
        f'save_path = {tmp_path}/out\n'
        'evaluate = none\n',
        encoding='utf-8',
    )
    res = runner.invoke(
        app, ['from-configfile', '-o', 'classify', '-c', str(ini_path)]
    )
    assert res.exit_code == 0, res.output
    assert (tmp_path / 'out' / 'model' / 'model.skops').is_file()


def test_config_classify_bad_evaluate(tmp_path):
    classes_dir = tmp_path / 'classes'
    classes_dir.mkdir()
    for name in ('X.fasta', 'Y.fasta'):
        shutil.copy(f'tests/data/syn_classes/{name}', classes_dir / name)
    ini_path = tmp_path / 'c.ini'
    ini_path.write_text(
        '[classify]\n'
        f'dir_path = {classes_dir}\n'
        'reference_path = tests/data/syn_classes/reference.fasta\n'
        'word = 15\n'
        f'save_path = {tmp_path}/out\n'
        'evaluate = maybe\n',
        encoding='utf-8',
    )
    res = runner.invoke(
        app, ['from-configfile', '-o', 'classify', '-c', str(ini_path)]
    )
    assert res.exit_code == 2
    assert "Invalid evaluate 'maybe'" in res.output


def test_unknown_objective():
    res = runner.invoke(
        app,
        ['from-configfile', '-o', 'phylogenic', '-c', 'data/parameters.ini'],
    )
    assert res.exit_code == 2


def test_help_has_no_emoji_shortcodes():
    group = typer.main.get_command(app)
    texts = []
    for command in group.commands.values():
        if command.help is not None:
            texts.append(command.help)
        for param in command.params:
            help_text = getattr(param, 'help', None)
            if help_text is not None:
                texts.append(help_text)
    for text in texts:
        assert not re.search(r':[a-z_]+:', text)


def test_virus_default_word(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-only-kmers',
            '--rpath',
            SYN_REF,
            '--spath',
            SYN_VAR,
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
        ],
    )
    assert res.exit_code == 0, res.output
    assert '  k            15' in res.output


def test_get_mutations_default_word(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-mutations',
            '--rpath',
            SYN_REF,
            '--spath',
            SYN_VAR,
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
            '--no-interactive',
        ],
    )
    assert res.exit_code == 0, res.output
    assert '  k            15' in res.output


def test_assembly_requires_word(tmp_path):
    res = runner.invoke(
        app,
        [
            'get-only-kmers',
            '--rpath',
            SYN_REF,
            '--spath',
            'tests/data/syn_edge/',
            '-s',
            '1',
            '--save-path',
            str(tmp_path),
        ],
    )
    assert res.exit_code == 2
    assert 'Error: --word is required with the assembly preset' in res.output
    assert 'Hint: Give an integer k with --word, or --word auto.' in res.output


def test_resolve_word():
    assert resolve_word('virus', None) == 15
    assert resolve_word('virus', 'auto') == 'auto'
    assert resolve_word('assembly', 21) == 21
    with pytest.raises(ValueError):
        resolve_word('assembly', None)


def test_cut_default_classical(tmp_path):
    res = runner.invoke(app, _only_kmers(str(tmp_path)))
    assert res.exit_code == 0, res.output
    run = json.loads(
        (tmp_path / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    assert run['parameters']['cut'] == 'classical'
    assert run['counts']['threshold_levels'] == 1
    assert run['counts']['threshold'] == run['counts']['classical_threshold']


def test_cut_multilevel(tmp_path):
    res = runner.invoke(app, _only_kmers(str(tmp_path), '--cut', 'multilevel'))
    assert res.exit_code == 0, res.output
    run = json.loads(
        (tmp_path / 'variant' / 'run.json').read_text(encoding='utf-8')
    )
    assert run['parameters']['cut'] == 'multilevel'
    assert run['counts']['threshold_levels'] >= 1
    assert run['counts']['threshold'] >= run['counts']['classical_threshold']


def test_cut_invalid(tmp_path):
    res = runner.invoke(app, _only_kmers(str(tmp_path), '--cut', 'otsu'))
    assert res.exit_code == 2


def test_config_cut_invalid(tmp_path):
    ini_path = tmp_path / 'm.ini'
    ini_path.write_text(
        '[mutations]\n'
        f'reference_path = {SYN_REF}\n'
        f'sequence_path = {SYN_VAR}\n'
        'word = 15\n'
        'step = 1\n'
        f'save_path = {tmp_path}/out\n'
        'cut = otsu\n',
        encoding='utf-8',
    )
    res = runner.invoke(
        app, ['from-configfile', '-o', 'get-mutations', '-c', str(ini_path)]
    )
    assert res.exit_code == 2
    assert "Invalid cut 'otsu'" in res.output
