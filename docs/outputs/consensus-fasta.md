# consensus.fasta

`get-mutations` writes `consensus.fasta` under `<save-path>/<class>/` with one FASTA record per reference contig, wrapped at 70 bases per line. Every called event whose sample fraction is strictly greater than 0.5 is applied to the reference sequence.

## Example

```text
>syn_ref
GACGGAAACACGTCTCTACGCCCCCGGCCGTGCGAGACTGATTTCTCAAAGCAGACCTACCATTCATTCA
TTATCCAGCTGCGCGGGTGGTGATAATCGAATTCGCCCGATGCGGTTCTTTCGAAGATCGGGAGTGATAA
```
