# hotspots.tsv

`get-mutations` writes `hotspots.tsv` under `<save-path>/<class>/` with one row per hotspot island formed by merging adjacent windows with Poisson `q <= 0.05`.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `start0` | 0-based inclusive island start |
| `end0` | 0-based exclusive island end |
| `n_sites` | Number of variant sites in the island |
| `fold` | Observed divided by expected sites (`n_sites / expected`) |
| `q_poisson` | Smallest Benjamini-Hochberg adjusted Poisson p-value in the island |
| `q_nb` | Smallest Benjamini-Hochberg adjusted negative binomial p-value, empty with `--hotspot-model poisson`. The background rate and dispersion are fitted by maximum likelihood on the windows that are not Poisson-significant, accounting for the removed windows (truncated likelihood); the negative binomial is used only when a likelihood-ratio test prefers it over Poisson at 0.05, otherwise the column repeats the Poisson test. |
| `confidence` | `high_confidence` (some window has `q_nb <= 0.05`) or `possible` |

## Example

From the SARS-CoV-2 tutorial (Alpha).

```text
contig	start0	end0	n_sites	fold	q_poisson	q_nb	confidence
NC_045512.2	27807	28405	10	12.821	1.768e-4	1.669e-2	high_confidence
NC_045512.2	28704	29003	6	15.359	1.768e-4	1.669e-2	high_confidence
```
