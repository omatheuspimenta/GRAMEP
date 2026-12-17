# kmers.tsv

`get-only-kmers` and `get-mutations` write `kmers.tsv` under `<save-path>/<class>/` for every k-mer counted in the class.

| Column | Meaning |
|---|---|
| `kmer` | K-mer sequence |
| `count` | Sample prevalence or total occurrences, per `--frequency` |
| `class` | Classification: `below_threshold`, `informative_shared`, or `exclusive` |

- `below_threshold`: count is strictly below the selected entropy threshold.
- `informative_shared`: count is at or above the threshold and the k-mer is present in the reference.
- `exclusive`: count is at or above the threshold and the k-mer is absent from the reference.

## Example

```text
kmer	count	class
AAGAAGCCTTGAATG	18	exclusive
AAAAACTTCGAGAAT	20	informative_shared
AAAAGACATAGCATC	1	below_threshold
```
