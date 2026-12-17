# plots/

`get-mutations` writes static figures under `<save-path>/<class>/plots/`. Each figure is saved as `<name>.svg` together with its plotted data in `<name>.tsv`.

| Plot | Condition | TSV columns |
|---|---|---|
| `lollipop` | At most 300 mutations | `contig`, `pos`, `ref`, `alt`, `type`, `fraction` |
| `density` | Always | `contig`, `start0`, `end0`, `density_per_kb` |
| `rainfall` | Always | `contig`, `pos`, `type`, `distance` |
| `threshold` | Always | `count_value`, `entropy_sum`, `selected` |
| `samples` | Always | `sample`, `window`, `count` |

`rainfall` records the distance in bases to the previous mutation on the same contig.

## Example

```text
contig	pos	ref	alt	type	fraction
syn_ref	3050	A	C	SNP	1.0
syn_ref	3100	C	G	SNP	0.9
```
