![logo](assets/logo.png){width="500" .center}

# GRAMEP - Genome vaRiation Analysis from the Maximum Entropy Principle

GRAMEP identifies genomic mutations without sequence alignment. It extracts k-mers that are exclusive to a sample class relative to a reference, selects informative k-mers using a maximum-entropy threshold, and anchors those k-mers to the reference to call variants.

## Features in 2.0

- **VCF and tabular outputs:** Writes `mutations.vcf` (VCF 4.3), `mutations.tsv`, `mutations.bed`, `per_sample.tsv`, and `consensus.fasta`.
- **Indel and structural calling:** Calls SNPs, insertions, and deletions, and records placed and unplaced structural signals.
- **Hotspot detection:** Computes windowed mutation density (`density.bedGraph`) and tests for hotspots using Poisson and negative binomial models (`hotspots.tsv`, `hotspots.bed`).
- **Stability diagnostic:** Subsamples input samples to evaluate threshold and k-mer stability (`stability.tsv`) and flags low-confidence runs.
- **HTML report:** Builds a self-contained `report.html` with summary tables and figures.
- **Automatic k selection:** Supports `--word auto` to choose k-mer length from the input sequences.

## Minimal example

```bash
gramep get-mutations --rpath reference.fasta --spath variant.fasta --word 15 --step 1 --save-path results
```

Outputs are written under `results/<class>/`.

## Documentation

- [Installation](install.md)
- [Which command](which-command.md)
- [Tutorials](tutorials/index.md)
- [Output files](outputs/index.md)
- [Troubleshooting](troubleshooting.md)
- [Migrating from 1.x](migration.md)
- [Python API](api.md)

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
