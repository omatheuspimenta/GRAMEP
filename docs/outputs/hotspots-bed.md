# hotspots.bed

`get-mutations` writes `hotspots.bed` under `<save-path>/<class>/` as a headerless 4-column BED file of detected hotspot islands.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `start0` | 0-based inclusive island start |
| `end0` | 0-based exclusive island end |
| `confidence` | `high_confidence` or `possible` |

## Example

From the SARS-CoV-2 tutorial (Alpha).

```text
NC_045512.2	27807	28405	high_confidence
NC_045512.2	28704	29003	high_confidence
```
