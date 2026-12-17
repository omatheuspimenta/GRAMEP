# Benchmarks

## Micro-benchmarks

Run the core micro-benchmarks with:

```sh
cargo bench -p gramep-core
```

Each benchmark measures a hot path in `gramep-core`:

- `kmer_iter/stranded_k15`: iterates all stranded 15-mers of `tests/data/syn_snp/reference.fasta` using `u64` packed k-mers.
- `kmer_iter/canonical_k15`: iterates all canonical 15-mers of `tests/data/syn_snp/reference.fasta` using `u64` packed k-mers.
- `kmer_iter/stranded_k40_u128`: iterates all stranded 40-mers of `tests/data/syn_snp/reference.fasta` using `u128` packed k-mers.
- `sample_kmers/syn_snp_20_records`: counts per-sample stranded 15-mers (skipping ambiguous k-mers) across the 20 records in `tests/data/syn_snp/variant.fasta`.
- `threshold/2000_values`: computes the entropy threshold from a 2,000-entry count histogram.

## Comparison with v1.3.0

Run the end-to-end comparison script with:

```sh
tools/bench.sh [RUNS]
```

`RUNS` defaults to 3. The script checks out tag `v1.3.0` in a temporary git worktree, builds `gramep` from both `v1.3.0` and the current tree into separate `uv` Python 3.14 virtual environments, and runs `get-only-kmers` (`-w 10 -s 1`) on `data/reference/SARS-CoV2_wuhan_refseq.fasta` against each variant in `data/VOCs` (`Alpha`, `Beta`, `Delta`, `Gamma`, `Omicron`) under GNU `/usr/bin/time`.

For the current tree, the script passes `--preset virus --frequency total --ambiguous drop-sequence`. These flags select the v1 rule so both versions compute the same exclusive k-mer sets.

The script writes two files:

- `benchmarks/results.tsv`: per-run wall time in seconds and peak RSS in kilobytes.
- `benchmarks/environment.txt`: timestamp, commit, kernel, CPU model, core count, total memory, and run count.

At the end, the script prints a summary table and exits `PASS` (status 0) only if the current tree's total wall time (sum of per-variant mean wall times) is less than or equal to v1.3.0's and its largest `max_rss_kb` is less than or equal to v1.3.0's; otherwise it prints `FAIL` and exits 1.

## Environment

Build with a system C compiler. If another toolchain's `cc` comes first on `PATH`, set `CC=/usr/bin/cc` before running `tools/bench.sh` or `cargo bench`.
