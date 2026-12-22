# per_sample.tsv

`get-mutations` writes `per_sample.tsv` under `<save-path>/<class>/` with one row per sample and event found in it.

| Column | Meaning |
|---|---|
| `sample` | Sample identifier |
| `contig` | Reference contig name |
| `pos` | 1-based start position of the variant |
| `ref` | Reference allele (includes preceding base for indels) |
| `alt` | Alternative allele (includes preceding base for indels) |
| `type` | Event type: `SNP`, `INS`, or `DEL` |
| `support` | `kmer`: an exclusive k-mer of the sample covers the event; `alignment`: the event is in mutations.tsv because other samples have such a k-mer, and this sample shows it in the alignment of one of its runs; `none`: no sample has an exclusive k-mer covering the event, so it is not in mutations.tsv (typically a rare difference next to a common one) |

## Example

```text
sample	contig	pos	ref	alt	type	support
s01	syn_ref	3050	A	C	SNP	kmer
s01	syn_ref	3100	C	G	SNP	kmer
```
