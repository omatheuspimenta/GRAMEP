# intersections.tsv

`get-intersection` writes `intersections.tsv` and the UpSet plot `intersections.png` directly under `<save-path>/`.

| Column | Meaning |
|---|---|
| `classes` | Class names joined by `-` |
| `n` | Number of shared mutations in this intersection |
| `mutations` | Comma-separated mutations formatted as `contig:posREF>ALT` |

## Example

```text
classes	n	mutations
Alpha-Delta	3	NC_045512.2:241C>T,NC_045512.2:14408C>T,NC_045512.2:23403A>G
```
