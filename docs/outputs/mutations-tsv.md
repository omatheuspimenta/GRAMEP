# mutations.tsv

`get-mutations` writes `mutations.tsv` under `<save-path>/<class>/` for every called SNP and indel. When `--apath` is provided, each variant is annotated with the most specific overlapping GFF3 feature.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `pos` | 1-based start position of the variant |
| `ref` | Reference allele (includes preceding base for indels) |
| `alt` | Alternative allele (includes preceding base for indels) |
| `type` | Event type: `SNP`, `INS`, or `DEL` |
| `n_samples` | Number of samples carrying the event: those with an exclusive k-mer of their own covering it and those showing it in the alignment of their run (`support` in per_sample.tsv) |
| `n_total` | Total number of samples in the class |
| `fraction` | Fraction of samples carrying the event (`n_samples / n_total`) |
| `n_kmers` | Distinct exclusive k-mers that cover the event, over all carrying samples. An event is reported only when at least one sample has an exclusive k-mer covering it. |
| `gene` | Gene name of the most specific overlapping GFF3 feature: its `gene` attribute, else the name of the gene it belongs to (followed through `Parent`), else its `Name`, else its `locus_tag`; empty when none exists (feature IDs are not used) and without `--apath` |
| `feature_type` | Most specific overlapping GFF3 feature type, empty without `--apath`. Features that cover a whole sequence (`region`, `chromosome`, `contig`, `supercontig`, `scaffold`, `databank_entry`) are not used. |
| `product` | Product description from GFF3 annotation, empty without `--apath` |
| `aa_change` | Protein change of the event in each overlapping CDS, as `gene:change` (for example `S:N501Y`, `ORF8:Q27*`, `S:H69_V70del`, `N:D3L` when adjacent substitutions carried by the same samples change one codon); several CDS are separated by `;`. Empty without `--apath` or outside CDS |

## Example

```text
contig	pos	ref	alt	type	n_samples	n_total	fraction	n_kmers	gene	feature_type	product	aa_change
syn_ref	3050	A	C	SNP	20	20	1.000000	15				
syn_ref	3100	C	G	SNP	18	20	0.900000	15				
```
