# plots/

`get-mutations` writes static figures under `<save-path>/<class>/plots/`. Each figure is saved as `<name>.svg` together with its plotted data in `<name>.tsv`.

| Plot | Condition | TSV columns |
|---|---|---|
| `lollipop` | At most 300 mutations | `contig`, `pos`, `ref`, `alt`, `type`, `n_samples`, `n_total`, `fraction`, `label`, `aa_change`, `gene`, `product` |
| `lollipop_genes` (TSV only) | With the lollipop and `--apath` | `contig`, `start`, `end`, `name`, `row`, `has_mutation` |
| `density` | Always | `contig`, `start0`, `end0`, `density_per_kb` |
| `rainfall` | Always | `contig`, `pos`, `type`, `distance` |
| `threshold` | Always | `count_value`, `entropy_sum`, `selected` |
| `samples` | Always | `sample`, `window`, `count` |
| `stability` | When `stability.tsv` exists | `n_samples`, `mean_jaccard`, `min_jaccard`, `max_jaccard` |

In `lollipop`, each needle is one event: its height is the share of samples carrying it and its label is the protein change (with `--apath`) or the nucleotide change. Gene boxes come from `gene` features of the annotation, or from CDS when the file has no `gene` features.

`rainfall` records the distance in bases to the previous mutation on the same contig.

Density and sample heatmap colours run from light blue (few mutations) to dark blue (many); grey means no mutation.

## Example

```text
contig	pos	ref	alt	type	n_samples	n_total	fraction	label	aa_change	gene	product
syn_ref	3050	A	C	SNP	20	20	1.0	A3050C			
syn_ref	3100	C	G	SNP	18	20	0.9	C3100G			
```
