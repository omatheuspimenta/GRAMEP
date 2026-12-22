# predictions.tsv

`predict` writes `predictions.tsv` under `<save-path>/` with the most probable class of each sample in `--predict-seq-path`, its probability and a confidence value. Every sample gets a class: there is no cutoff, so low values of `confidence` are for the reader to judge. When predicted samples are identical to training samples, `predict` prints a warning (`Warning: 20 of 20 predicted samples were seen in training; their predictions are not an independent test`).

| Column | Meaning |
|---|---|
| `sample` | Sample record identifier from the input FASTA |
| `predicted_class` | Most probable class (the first in alphabetical order on a tie) |
| `probability` | Probability of the predicted class (mean over the trees of the random forest) |
| `confidence` | Difference between the probabilities of the most probable and the second most probable class, from 0 (tie) to 1 (certain) |

## Example

```text
sample	predicted_class	probability	confidence
y01	Y	1.000000	1.000000
y02	Y	1.000000	1.000000
```
