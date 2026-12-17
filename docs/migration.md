# Migrating from 1.x

GRAMEP 2.0 replaces the k-mer counter and variant caller, updates CLI options and output files, and removes `grid-search`.

## Requirements

- Python 3.14 or newer is required.
- Prebuilt wheels target Linux `x86_64` and `aarch64` (glibc and musl) using the Python stable ABI.
- `biopython` and `thefuzz` are no longer dependencies.
- `pandas`, `gffpandas`, `joblib`, `joblib-progress`, and `seaborn` are no longer dependencies; `skops` is new.

## Renamed and removed options

| 1.x | 2.0 |
|---|---|
| `--dictonary` | Renamed to `--dictionary`; the old spelling still works with a deprecation warning on stderr. |
| `--intersection-seletion` | Renamed to `--selection`; the old spelling still works with a deprecation warning on stderr. |
| `--mode` (`get-mutations`) | Deprecated, accepted, and ignored; indels are always called. Prints `Warning: --mode is deprecated and ignored; indels are always called.`. |
| `--snps-max` (`get-mutations`) | Removed; passing it fails with a "No such option" error. |
| `--create-report` (`get-mutations`) | Removed; the report is always written. Passing it fails with a "No such option" error. |
| `--chunk-size` (`get-mutations`, `classify`, `predict`) | Removed from `get-mutations`, `classify`, and `predict` ("No such option"). `get-only-kmers` still accepts it with no effect. |
| `--step`/`-s`, `--get-kmers`, `--dictionary`/`--dictonary`/`-d` (`classify`) | Removed ("No such option"); `--reference-path` is now required. |
| `--word`/`-w`, `--step`/`-s`, `--dir-path`/`-dpath`, `--dict`/`-d`, `--load-ranges-path`/`-lrpath`, `--load-model-path`/`-lmpath` (`predict`) | Removed ("No such option"); use `--model`. |
| `--min-word`, `--max-word`, `--min-step`, `--max-step` | Removed with `grid-search`; passing them fails with a "No such option" error. |
| `grid-search` | Removed. Running it prints `Error: grid-search was removed` and `Hint: Use --word auto with get-only-kmers or get-mutations.` and exits with code 2. |

## New options

`get-only-kmers` and `get-mutations` add the following options:

- `--word auto`: chooses `k` from the reference and the samples.
- `--preset virus|assembly`: selects the preset explicitly.
- `--stranded` / `--canonical`: selects stranded or canonical k-mer counting.
- `--frequency prevalence|total`: chooses between sample prevalence and total k-mer counts.
- `--ambiguous skip-kmer|drop-sequence`: controls handling of ambiguous bases.
- `--threads`: sets the worker thread count.
- `--memory`: sets the memory budget for partitioned counting.
- `--force`: allows overwriting an existing output directory.
- `--quiet` / `-q`: suppresses progress output on stderr.

`get-mutations` also adds:

- `--window`: sets the window size for mutation density and hotspot detection.
- `--hotspot-model both|poisson`: selects the hotspot statistical model.
- `--no-interactive`: omits interactive Plotly figures from `report.html`.

## Output files

Every per-class file is written under `<save-path>/<class>/` without the `<class>_` prefix. See [Output files](outputs/index.md) for the full format reference.

| 1.x file | 2.0 file |
|---|---|
| `<class>_ExclusiveKmers.txt`, `<class>_ExclusiveKmers.sav`, `<class>_FreqExclusiveKmers.csv`, `<class>_IntersectionKmers.txt`, `<class>_IntersectionKmers.sav` | `kmers.tsv` (with `threshold.tsv`) |
| `<class>_variations.txt`, `<class>_variations.sav`, `<class>_report.csv` | `mutations.tsv`, `mutations.vcf`, `per_sample.tsv` |
| `<class>_variations.bed3` | `mutations.bed` |
| `<class>_reference.fasta` | `consensus.fasta` |
| `results.pdf` | `report.html` and `plots/` |
| `intersections.txt` | `intersections.tsv` (`intersections.png` is still written) |
| `classify/model/model.sav`, `classify/model/ranges.sav` | `<save-path>/model/model.skops`, `kmers.txt`, `metadata.json` |
| `classify/results/metrics.txt`, `classify/results/confusion_matrix.pdf`, `classify/results/dataframe.csv` | `<save-path>/evaluation.tsv` and the `evaluation` entry of `metadata.json` (confusion matrix summed over folds) |
| `predict_data.csv` | `predictions.tsv` |

New files with no 1.x counterpart:

- `structural_signals.tsv`
- `density.bedGraph`
- `hotspots.tsv`
- `hotspots.bed`
- `stability.tsv`
- `run.json`

## Behaviour changes

- The k-mer count threshold is refined by default (`--cut multilevel`) on large collections; results on small collections such as the article's variant sets do not change. Use `--cut classical` for the 1.x single cut.
- An existing output folder is refused unless `--force` is given; files are overwritten, never appended.
- Sample and class names keep inner dots (`B.1.1.7.fasta` gives `B.1.1.7`). `.fa`, `.fna`, and `.fas` files are discovered in directories.
- A FASTA file passed as `--spath` treats records as samples (`virus` preset, stranded k-mers); a directory treats files as samples (`assembly` preset, canonical k-mers). See [Which command](which-command.md) and the [SARS-CoV-2 tutorial](tutorials/virus.md).
- `get-mutations` requires `--step 1`; other values exit with code 2.
- Mutations are called by anchoring exclusive k-mers to the reference. Indels are left-normalised and written in VCF style with the preceding base. Positions are 1-based in TSV and VCF, and 0-based half-open in BED.
- `get-intersection` reads each class's `mutations.tsv`.
- Errors print an `Error:` line and a `Hint:` line on stderr, with exit code 2 for input and option errors and exit code 1 for internal errors (including the issue tracker URL).
- Progress and log messages go to stderr; stdout ends with a summary table.
- Configuration files: `[classify]` keys are `dir_path`, `reference_path`, `word`, `save_path`, `evaluate`, `folds`, `seed`; `[predict]` keys are `model`, `predict_seq_path`, `save_path` (see `data/parameters.ini`).
- `classify` and `predict` no longer scale features with `MinMaxScaler`.

## Python API

- Removed modules: `gramep.grid_search`, `gramep.classify_utils`, `gramep.data_io`, `gramep.graphics`, `gramep.helpers`, and `gramep.kmers_utils`.
- New modules: `gramep.features` (`count_matrix`), `gramep.evaluate` (`evaluate`, cross-validation that selects k-mers inside each fold), `gramep.classification` (`train`, `predict`, `discover_classes`, `prediction_warnings`), `gramep.model_io` (`write_model_dir`, `read_model_dir`), `gramep.plots`, and `gramep.report`. See [Python API](api.md).
- The extension module `gramep.utilrs` exposes only `exclusive_kmers`, `call_mutations`, and `count_matrix`.
