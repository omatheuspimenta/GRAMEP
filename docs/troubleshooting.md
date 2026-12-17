# Troubleshooting

## Exit codes

- `0`: Command completed without errors.
- `2`: Input, option, or file-system error. GRAMEP prints `Error:` and `Hint:` lines to standard error.
- `1`: Unexpected internal error. GRAMEP prints `Error:` and `Hint:` lines with the issue tracker URL to standard error.

## Common errors and hints

| Message pattern | Meaning | What to do |
|---|---|---|
| `cannot read ...` | Input or reference file cannot be opened | Check that the path exists and that the file can be read. |
| `input file ... is empty` | FASTA file has zero bytes or no records | Give a FASTA file with at least one sequence. |
| `... is not a FASTA file` | File does not start with a FASTA header | GRAMEP reads FASTA files, plain or gzip-compressed. |
| `invalid k-mer size` | `--word` is outside the supported range | Use `--word` with a value from 3 to 64, or `--word auto`. |
| `shorter than k = ...` | A sequence is shorter than the chosen k-mer length | Use a smaller `--word` or remove the short sequences. |
| `no samples were found` | Sample path has no readable FASTA records or files | Check that the sample path holds FASTA records or files. |
| `... has too few samples` | Class has fewer than two samples | Each class needs at least two samples. |
| `... is not supported by get-mutations` | `--step` other than `1` was passed to `get-mutations` | Use `--step 1`. |
| `unknown sample id` | A sample identifier does not match any input record or file | Check the sample ids against the FASTA headers or file names. |
| `output already exists` | Target output directory or file already exists | Use `--force` to overwrite it, or choose another `--save-path`. |
| `unknown preset` | `--preset` is not a valid preset name | Use `--preset virus` or `--preset assembly`. |

## Quiet mode

Pass `--quiet` (`-q`) to `get-only-kmers` or `get-mutations` to suppress progress updates and informational messages. Only the final summary table is written to standard output; errors still print to standard error.

## Low-confidence warning and `stability.tsv`

During `get-only-kmers` and `get-mutations`, GRAMEP subsamples the input class and compares each replicate's exclusive k-mer set against the full set using Jaccard similarity. Per-replicate results are written to `stability.tsv` with columns `n_samples`, `replicate`, `threshold`, `n_exclusive`, and `jaccard_to_full`.

If the class has too few samples for subsampling or the mean Jaccard similarity falls below the threshold, GRAMEP emits a `low confidence:` warning, records it in `run.json`, and displays a banner at the top of `report.html`. The comparison uses the largest subsample size of at most half the class. Check `stability.tsv` to inspect replicate variability and add more samples if the exclusive k-mer set is unstable.
