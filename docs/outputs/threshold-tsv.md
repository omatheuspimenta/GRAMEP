# threshold.tsv

`get-only-kmers` and `get-mutations` write `threshold.tsv` under `<save-path>/<class>/` with one row per distinct k-mer count value, ordered from the highest count down.

## How the threshold is chosen

- The classical threshold is the single maximum-entropy cut of the count distribution (GRAMEP 1.x).
- On large collections this cut falls very low (AY.3, 14 237 genomes: 8 samples), so thousands of rare variants count as exclusive.
- With `--cut classical` (default), the classical threshold is used.
- With `--cut multilevel`, when the classical cut keeps k-mers present in at most half the samples, GRAMEP partitions the count distribution into more maximum-entropy levels, one level at a time, and raises the threshold to the top cut while that cut stays at or below half the samples (AY.3: 129, 6 levels). The threshold is never lower than the classical one, and no k-mer present in more than half the samples is dropped. When the classical cut is already above half the samples (as in the article's variant sets of about 50 genomes), it is kept.
- When to use `multilevel`: on large, homogeneous collections when only frequent variants matter. On 20 SARS-CoV-2 lineages it reported the same variants at frequency 1 % or more, far fewer rare variants, and ran about 16 % faster. On diverse populations (for example DENV or HBV collections) it can raise the threshold above the prevalence of real variants and miss them.
- Only prevalence counts are refined; with `--frequency total` the classical cut is always used.
- `run.json` reports `threshold`, `classical_threshold` and `threshold_levels`; the `selected` column marks count values at or above `threshold`.

| Column | Meaning |
|---|---|
| `count_value` | Distinct k-mer count value |
| `n_kmers` | Number of distinct k-mers with this exact count |
| `cumulative_kmers` | Number of distinct k-mers with this count or higher |
| `entropy_sum` | Cumulative entropy sum at the last cut inside this count value |
| `selected` | `1` when `count_value` is at or above the selected threshold, `0` otherwise |

## Example

```text
count_value	n_kmers	cumulative_kmers	entropy_sum	selected
20	1656	1656	21.562780	1
19	1500	3156	21.558745	1
18	30	3186	22.205889	1
```
