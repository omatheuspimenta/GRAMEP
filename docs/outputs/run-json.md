# run.json

`get-only-kmers` and `get-mutations` write `run.json` under `<save-path>/<class>/` as a JSON manifest of run parameters, input digests, counts, and resource usage. Setting `SOURCE_DATE_EPOCH` fixes the `started` timestamp.

| Key | Meaning |
|---|---|
| `version` | GRAMEP version string |
| `command` | Subcommand name (`get-only-kmers` or `get-mutations`) |
| `preset` | Selected preset name |
| `parameters` | Object of CLI and resolved configuration parameters |
| `k_selection` | Object with `mode`, `value`, `reason`, and `evaluated` |
| `seed` | Random seed used for subsampling and stability |
| `inputs` | Input paths and SHA-256 digests for `reference`, `samples`, and `annotation` |
| `class` | Class name |
| `counts` | Object of k-mer, event, and signal counts, including `threshold` (the threshold used), `classical_threshold` and `threshold_levels` (see [threshold.tsv](threshold-tsv.md)) and `n_uncovered_events` (sample and difference pairs found next to an exclusive k-mer but not covered by an exclusive k-mer of that sample; see the `support` column of per_sample.tsv), `n_rescued` and `max_ambiguous_samples` (with `--frequency prevalence` and `--ambiguous skip-kmer`: k-mers made exclusive by the callable-sample rule, see [kmers.tsv](kmers-tsv.md), and the largest number of samples with an ambiguous base in one reference window) |
| `stability` | Object with `pool` size and `scale` factor |
| `warnings` | List of warning strings (including `low confidence: ...` when triggered) |
| `started` | UTC start timestamp (`YYYY-MM-DDTHH:MM:SSZ`) |
| `wall_seconds` | Elapsed wall time in seconds |
| `peak_rss_bytes` | Peak resident set size in bytes |
| `peak_tmp_bytes` | Peak temporary disk usage in bytes |
| `density` | Present for `get-mutations`: `window`, `model`, `nb_fallback`, `nb_size`, `nb_rate`, `n_windows`, `n_masked`, `n_islands`. `nb_size` and `nb_rate` (background sites per callable base) are the negative-binomial fit, null when the likelihood-ratio test keeps Poisson (`nb_fallback` true). |

## Example

```json
{
  "version": "2.0.0",
  "command": "get-mutations",
  "class": "variant",
  "preset": "virus",
  "k_selection": {
    "evaluated": [],
    "mode": "fixed",
    "reason": null,
    "value": 15
  },
  "warnings": [
    "low confidence: mean Jaccard 0.650 at n = 10 is below 0.9"
  ]
}
```
