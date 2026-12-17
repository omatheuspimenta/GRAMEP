# mutations.tsv

`get-mutations` writes `mutations.tsv` under `<save-path>/<class>/` for every called SNP and indel. When `--apath` is provided, each variant is annotated with the most specific overlapping GFF3 feature.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `pos` | 1-based start position of the variant |
| `ref` | Reference allele (includes preceding base for indels) |
| `alt` | Alternative allele (includes preceding base for indels) |
| `type` | Event type: `SNP`, `INS`, or `DEL` |
| `n_samples` | Number of samples carrying the event |
| `n_total` | Total number of samples in the class |
| `fraction` | Fraction of samples carrying the event (`n_samples / n_total`) |
| `n_kmers` | Distinct exclusive k-mers that cover the event, over all carrying samples. A sample carries an event only when one of its exclusive k-mers covers it. |
| `gene` | Gene name from GFF3 annotation, empty without `--apath` |
| `feature_type` | Most specific overlapping GFF3 feature type, empty without `--apath` |
| `product` | Product description from GFF3 annotation, empty without `--apath` |

## Example

```text
contig	pos	ref	alt	type	n_samples	n_total	fraction	n_kmers	gene	feature_type	product
syn_ref	3050	A	C	SNP	20	20	1.000000	15			
syn_ref	3100	C	G	SNP	18	20	0.900000	15			
```
