# predictions.tsv

`predict` writes `predictions.tsv` under `<save-path>/` with the predicted class and highest class probability for each sample in `--predict-seq-path`. Samples whose highest class probability is below `0.5` are labelled `unassigned`. When predicted samples are identical to training samples, `predict` prints a warning (`Warning: 20 of 20 predicted samples were seen in training; their predictions are not an independent test`).

| Column | Meaning |
|---|---|
| `sample` | Sample record identifier from the input FASTA |
| `predicted_class` | Predicted class name, or `unassigned` when `probability` is below `0.5` |
| `probability` | Highest predicted class probability |

## Example

```text
sample	predicted_class	probability
y01	Y	1.000000
y02	Y	1.000000
```
