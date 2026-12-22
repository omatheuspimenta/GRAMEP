# stability.tsv

`get-only-kmers` and `get-mutations` write `stability.tsv` under `<save-path>/<class>/` with subsampling stability replicates. When the mean `jaccard_to_full` at the largest subsample size of at most half the class is below 0.9, or when there are too few samples to subsample, a `low confidence: ...` warning is added to `run.json` and `report.html`.

With `--frequency prevalence` and `--ambiguous skip-kmer`, each replicate also applies the callable-sample rule of [kmers.tsv](kmers-tsv.md) (`exclusive_callable`) with the ambiguous bases of its own genomes, and the full run's exclusive k-mers include the rescued ones.

| Column | Meaning |
|---|---|
| `n_samples` | Subsample size |
| `replicate` | Replicate index |
| `threshold` | Selected entropy threshold for this replicate |
| `n_exclusive` | Number of exclusive k-mers in this replicate |
| `jaccard_to_full` | Jaccard index of the replicate's exclusive k-mers with the full run |

## Example

```text
n_samples	replicate	threshold	n_exclusive	jaccard_to_full
10	0	10	15	0.500000
20	0	18	30	1.000000
```
