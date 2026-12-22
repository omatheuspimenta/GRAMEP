# Which command

Choose a subcommand based on your task:

| I want to… | Command |
|---|---|
| Extract exclusive k-mers only | `get-only-kmers` |
| Call mutations, write VCF/tables, and build a report | `get-mutations` |
| Find shared mutations between classes | `get-intersection` |
| Train a sequence classifier | `classify` |
| Predict classes for new sequences | `predict` |
| Run a command from a configuration file | `from-configfile` |

## `get-only-kmers`

Selects informative and exclusive k-mers for a class and writes `kmers.tsv`, `threshold.tsv`, `stability.tsv`, and `run.json`.

Main options:

- `--rpath`: Path to the reference FASTA file.
- `--spath`: Path to the sample FASTA file or directory.
- `--save-path`: Directory where results are written.
- `--word`, `-w`: K-mer length (3 to 64) or `auto`. Default `15` with the `virus` preset; required with the `assembly` preset.
- `--step`, `-s`: Step size between k-mers.
- `--preset`: Parameter preset (`virus` or `assembly`). Defaults to `virus` for a file and `assembly` for a directory.
- `--stranded` / `--canonical`: Count k-mers on the input strand only or merge reverse complements.
- `--frequency`: Count per k-mer (`prevalence` or `total`).
- `--cut`: Threshold method, `classical` (default, the GRAMEP 1.x single cut) or `multilevel`. See [threshold.tsv](outputs/threshold-tsv.md).
- `--ambiguous`: Handling of ambiguous bases (`skip-kmer` or `drop-sequence`).
- `--threads`: Number of worker threads.
- `--memory`: Memory budget (for example `512M` or `4G`) before spilling counts to disk.
- `--force`: Overwrite existing results.
- `--quiet`, `-q`: Print only the summary table.

## `get-mutations`

Calls SNPs, indels, and structural signals from exclusive k-mers, detects hotspots, generates figures, and builds `report.html`.

Main options:

- `--rpath`: Path to the reference FASTA file.
- `--spath`: Path to the sample FASTA file or directory.
- `--save-path`: Directory where results are written.
- `--word`, `-w`: K-mer length (3 to 64) or `auto`. Default `15` with the `virus` preset; required with the `assembly` preset.
- `--step`, `-s`: Step size between k-mers (must be `1`).
- `--apath`: Optional GFF3 annotation file to populate `gene`, `feature_type`, and `product`.
- `--preset`, `--stranded` / `--canonical`, `--frequency`, `--cut`, `--ambiguous`, `--threads`, `--memory`: Same as `get-only-kmers`.
- `--window`: Density window size in bases.
- `--hotspot-model`: Hotspot test model (`both` or `poisson`).
- `--no-interactive`: Embed static SVG figures instead of interactive Plotly figures in `report.html`.
- `--force`: Overwrite existing results.
- `--quiet`, `-q`: Print only the summary table.

## `get-intersection`

Computes shared mutations across class directories produced by `get-mutations` and writes `intersections.tsv`.

Main options:

- `--save-path`: Directory containing per-class result folders.
- `--selection`, `-selection`: `ALL` or class names joined by `-` (for example `variant1-variant2`).
- `--force`: Overwrite existing `intersections.tsv`.

## `classify`

Trains a Random Forest classifier (100 trees) on the union of each class's exclusive k-mers selected on all samples (treating records of each class file as samples under the `virus` preset), and writes [`model/`](outputs/model-dir.md) and [`evaluation.tsv`](outputs/evaluation-tsv.md) under `<save-path>/`.

Main options:

- `--dir-path`, `-dpath`: Directory with one FASTA file per class (`B.1.1.7.fasta` gives `B.1.1.7`; at least two class files, each with at least two samples). Required.
- `--reference-path`, `-rpath`: Reference FASTA file; k-mers found in the reference are not used as features. Required.
- `--save-path`: Directory where `model/` and `evaluation.tsv` are written. Required.
- `--word`, `-w`: Integer k-mer length. Required.
- `--stranded` / `--canonical`, `--frequency` (`prevalence` or `total`), `--ambiguous` (`skip-kmer` or `drop-sequence`), `--threads`: Same as `get-only-kmers`.
- `--evaluate`: Evaluation mode (`cv` or `none`, default `cv`). `cv` runs stratified group k-fold cross-validation in which exclusive k-mers are selected on the training samples of each fold only; exact duplicate sequences are kept in the same fold.
- `--folds`: Number of cross-validation folds (default `5`, at least `2`).
- `--seed`: Random seed (default `0`).
- `--force`: Overwrite an existing `<save-path>/model/`.

## `predict`

Classifies sequences in a FASTA file using a trained model directory and writes [`predictions.tsv`](outputs/predictions-tsv.md) under `<save-path>/`. Every sample gets its most probable class, with its `probability` and a `confidence` column (the margin over the second most probable class), and a warning is printed if any predicted samples are identical to training samples.

Main options:

- `--model`: Model directory written by `classify` (`<save-path>/model`). Required.
- `--predict-seq-path`, `-pseqpath`: FASTA file to classify. Required.
- `--save-path`: Directory where `predictions.tsv` is written. Required.
- `--force`: Overwrite existing results.

## `from-configfile`

Runs one of `get-mutations`, `get-intersection`, `classify`, or `predict` from a configuration file.

Main options:

- `--objective`, `-o`: Command objective (`get-mutations`, `get-intersection`, `classify`, or `predict`).
- `--config-file`, `-c`: Path to the configuration file.
