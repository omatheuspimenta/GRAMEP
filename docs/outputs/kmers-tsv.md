# kmers.tsv

`get-only-kmers` and `get-mutations` write `kmers.tsv` under `<save-path>/<class>/` for every k-mer counted in the class.

| Column | Meaning |
|---|---|
| `kmer` | K-mer sequence |
| `count` | Sample prevalence or total occurrences, per `--frequency` |
| `class` | Classification: `below_threshold`, `informative_shared`, `exclusive`, or `exclusive_callable` |

- `below_threshold`: count is strictly below the selected entropy threshold and the k-mer is not `exclusive_callable`.
- `informative_shared`: count is at or above the threshold and the k-mer is present in the reference.
- `exclusive`: count is at or above the threshold and the k-mer is absent from the reference.
- `exclusive_callable`: count is below the threshold, the k-mer is absent from the reference, and it passes the threshold relative to the samples that can show it: `count × n_samples ≥ threshold × callable`, where `callable` is the number of samples with no ambiguous base (such as `N`) in the k-mer's reference window. These k-mers are used for mutation calling like `exclusive` ones. Applies in `get-only-kmers` and `get-mutations` with `--frequency prevalence` and `--ambiguous skip-kmer`.

## Example

```text
kmer	count	class
AAGAAGCCTTGAATG	18	exclusive
AAAAACTTCGAGAAT	20	informative_shared
AAAAGACATAGCATC	1	below_threshold
```
