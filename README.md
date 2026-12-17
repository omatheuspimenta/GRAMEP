<img src="https://gramep.readthedocs.io/en/latest/assets/logo.png" width="700">

# GRAMEP - Genome vaRiation Analysis from the Maximum Entropy Principle

[![Documentation Status](https://readthedocs.org/projects/gramep/badge/?version=latest)](https://gramep.readthedocs.io/en/latest/?badge=latest)
[![codecov](https://codecov.io/gh/omatheuspimenta/GRAMEP/graph/badge.svg?token=U467OQ6A9L)](https://codecov.io/gh/omatheuspimenta/GRAMEP)
[![CI](https://github.com/omatheuspimenta/GRAMEP/actions/workflows/ci.yml/badge.svg)](https://github.com/omatheuspimenta/GRAMEP/actions/workflows/ci.yml)
[![pypi](https://badge.fury.io/py/gramep.svg)](https://pypi.org/project/gramep/)

GRAMEP identifies genomic mutations without sequence alignment. It extracts k-mers exclusive to a sample class relative to a reference, applies a maximum-entropy threshold, and calls SNPs, indels, and hotspots.

For full details, see the [documentation](https://gramep.readthedocs.io/).

## Quick start

GRAMEP requires Python 3.14 or newer.

### Install

```bash
pip install gramep
```

For interactive Plotly figures in HTML reports:

```bash
pip install "gramep[interactive]"
```

### Run

```bash
gramep get-mutations --rpath reference.fasta --spath variant.fasta --word 15 --step 1 --save-path results
```

### Outputs

Results are written to `results/<class>/` and include:

- `mutations.vcf`, `mutations.tsv`, `mutations.bed`, `per_sample.tsv`, `consensus.fasta`
- `kmers.tsv`, `threshold.tsv`, `stability.tsv`, `structural_signals.tsv`
- `density.bedGraph`, `hotspots.tsv`, `hotspots.bed`
- `plots/`, `run.json`, and `report.html`

## Citation
> Pimenta-Zanon, M.H., Kashiwabara, A.Y., Vanzela, A.L.L. et al. GRAMEP: an alignment-free method based on the maximum entropy principle for identifying SNPs. BMC Bioinformatics 26, 66 (2025). https://doi.org/10.1186/s12859-025-06037-z

```bibtex
@article{PimentaZanon2025,
  title = {GRAMEP: an alignment-free method based on the maximum entropy principle for identifying SNPs},
  volume = {26},
  ISSN = {1471-2105},
  url = {http://dx.doi.org/10.1186/s12859-025-06037-z},
  DOI = {10.1186/s12859-025-06037-z},
  number = {1},
  journal = {BMC Bioinformatics},
  publisher = {Springer Science and Business Media LLC},
  author = {Pimenta-Zanon,  Matheus Henrique and Kashiwabara,  André Yoshiaki and Vanzela,  André Luís Laforga and Lopes,  Fabricio Martins},
  year = {2025},
  month = feb 
}
```

##### Acknowledgements

* This study was financed in part by the Coordenação de Aperfeiçoamento de Pessoal de Nível Superior - Brasil (CAPES) - Finance Code 001, the Fundação Araucária, Governo do Estado do Paraná/SETI (Grant number 035/2019, 138/2021 and NAPI - Bioinformática).
