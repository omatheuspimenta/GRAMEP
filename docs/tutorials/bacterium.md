# Tutorial: bacterial isolates

This tutorial uses a synthetic data set (`tests/data/syn_multi/`) as a stand-in until real bacterial data is chosen.

## Prepare the sample directory

Copy the sample FASTA files into a directory named `isolates`:

<!-- test -->
```bash
mkdir -p isolates
cp tests/data/syn_multi/samples/*.fasta isolates/
```

## Run `get-mutations`

Run `get-mutations` with the directory path as `--spath`, using `--word 21`, `--threads 2`, and `--memory 1G`:

<!-- test -->
```bash
gramep get-mutations --rpath tests/data/syn_multi/reference.fasta --spath isolates --word 21 --step 1 --threads 2 --memory 1G --save-path results
```

## Inspect the output tables

View the first eight columns of `mutations.tsv` and the first five lines of `per_sample.tsv`:

<!-- test -->
```bash
cut -f 1-8 results/isolates/mutations.tsv
head -n 5 results/isolates/per_sample.tsv
```

## What to look at

- **Assembly preset:** Passing a directory to `--spath` selects the `assembly` preset. Each file in the directory is treated as one sample, canonical k-mers are counted, and the output class is named after the directory (`isolates`).
- **Longer k-mer length:** Bacterial genomes are larger than viral genomes. A longer k-mer such as `--word 21` reduces random k-mer collisions with the reference.
- **`--threads` and `--memory`:** `--threads 2` sets the number of worker threads. `--memory 1G` sets the memory budget; when k-mer counts exceed this limit, they spill to disk under the save path.
- **`fraction`:** Gives the share of samples (`n_samples / n_total`) carrying each mutation. Here `chrC 850 A>C` has fraction `1.000000` (20 of 20 samples) and `chrC 900 C>G` has fraction `0.900000` (18 of 20 samples).
- **Stability check:** `results/isolates/stability.tsv` records subsampling checks for threshold and k-mer stability and flags low-confidence runs.
