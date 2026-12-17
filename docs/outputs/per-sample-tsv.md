# per_sample.tsv

`get-mutations` writes `per_sample.tsv` under `<save-path>/<class>/` with one row per sample and called variant.

| Column | Meaning |
|---|---|
| `sample` | Sample identifier |
| `contig` | Reference contig name |
| `pos` | 1-based start position of the variant |
| `ref` | Reference allele (includes preceding base for indels) |
| `alt` | Alternative allele (includes preceding base for indels) |
| `type` | Event type: `SNP`, `INS`, or `DEL` |

## Example

```text
sample	contig	pos	ref	alt	type
s01	syn_ref	3050	A	C	SNP
s01	syn_ref	3100	C	G	SNP
```
