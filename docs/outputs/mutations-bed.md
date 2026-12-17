# mutations.bed

`get-mutations` writes `mutations.bed` under `<save-path>/<class>/` as a headerless 4-column BED file of called variants. Each interval spans the reference allele in 0-based half-open coordinates.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `start0` | 0-based inclusive start position (`pos - 1`) |
| `end0` | 0-based exclusive end position (`pos - 1 + len(ref)`) |
| `name` | Variant label formatted as `ref>alt` |

## Example

```text
syn_ref	3049	3050	A>C
syn_ref	3099	3100	C>G
```
