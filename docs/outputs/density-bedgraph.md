# density.bedGraph

`get-mutations` writes `density.bedGraph` under `<save-path>/<class>/` as a headerless 4-column bedGraph file of windowed mutation density. The default window size is the longest contig divided by 100, clamped to 100..10000 bases, and `--window` overrides it. Windows with no callable base or with fewer than half callable bases (masked) are omitted.

| Column | Meaning |
|---|---|
| `contig` | Reference contig name |
| `start0` | 0-based inclusive window start |
| `end0` | 0-based exclusive window end |
| `density_per_kb` | `sites * 1000 / callable` bases in the window |

## Example

From the SARS-CoV-2 tutorial (Alpha).

```text
NC_045512.2	0	299	3.344482
NC_045512.2	897	1196	6.688963
NC_045512.2	2990	3289	6.756757
```
