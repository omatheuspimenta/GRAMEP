# structural_signals.tsv

`get-mutations` writes `structural_signals.tsv` under `<save-path>/<class>/` to record structural variant signals detected from k-mer anchor pairs.

| Column | Meaning |
|---|---|
| `sample` | Sample identifier |
| `type` | Signal type: `DEL`, `INS`, `INV`, `BND`, or `.` when unplaced |
| `contig1` | 1st breakpoint contig name, or `.` when unplaced |
| `pos1` | 1-based 1st breakpoint position, or `.` when unplaced |
| `contig2` | 2nd breakpoint contig name, or `.` when unplaced |
| `pos2` | 1-based 2nd breakpoint position, or `.` when unplaced |
| `length` | Signal length in bases, or `.` when unplaced |
| `status` | `placed` (both flanks anchored) or `unplaced` (flanks could not be placed) |

## Example

From the SARS-CoV-2 tutorial (Alpha).

```text
sample	type	contig1	pos1	contig2	pos2	length	status
MZ082576.1	.	.	.	.	.	.	unplaced
MZ288121.1	.	.	.	.	.	.	unplaced
```

The Alpha run has only unplaced signals, so no placed example is shown.
