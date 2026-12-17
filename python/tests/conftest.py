import configparser
from pathlib import Path

import pytest

from gramep.config import run_config
from gramep.mutations import call_mutations_v2

REF_PATH = 'data/reference/SARS-CoV2_wuhan_refseq.fasta'


@pytest.fixture(scope='session')
def outdir(tmp_path_factory) -> Path:
    return tmp_path_factory.mktemp('gramep_out')


@pytest.fixture(scope='session')
def mutations_dir(outdir) -> str:
    """Outputs of the five VOCs from the anchor-based caller."""
    path = str(outdir / 'mutations') + '/'
    vocs = ('Alpha', 'Beta', 'Delta', 'Gamma', 'Omicron')
    config = run_config('virus', 10, 1, None, None, None)
    for v in vocs:
        call_mutations_v2(
            reference_path=REF_PATH,
            sequence_path=f'data/VOCs/{v}.fasta',
            save_path=path,
            preset='virus',
            config=config,
        )
    return path


@pytest.fixture(scope='session')
def classify_dir(outdir) -> str:
    return str(outdir / 'classify') + '/'


@pytest.fixture(scope='session')
def config_file(outdir, mutations_dir, classify_dir) -> str:
    parser = configparser.ConfigParser()
    parser.read('data/parameters.ini', encoding='utf-8')
    for section in ('mutations', 'intersection'):
        parser[section]['save_path'] = mutations_dir
    parser['classify']['save_path'] = classify_dir
    parser['predict']['model'] = classify_dir + 'model'
    parser['predict']['save_path'] = str(outdir / 'predict')
    ini_path = outdir / 'parameters.ini'
    with ini_path.open('w', encoding='utf-8') as f:
        parser.write(f)
    return str(ini_path)
