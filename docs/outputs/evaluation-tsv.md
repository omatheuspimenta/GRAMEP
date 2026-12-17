# evaluation.tsv

`classify` writes `evaluation.tsv` under `<save-path>/` when `--evaluate cv` is set (the default). It records per-fold stratified group k-fold cross-validation metrics (selecting exclusive k-mers on the training samples of each fold only, and keeping exact duplicate sequences in the same fold), followed by `mean` and `std` summary rows.

| Column | Meaning |
|---|---|
| `fold` | Fold index (1-based), `mean`, or `std` |
| `n_train` | Number of training samples in the fold |
| `n_test` | Number of test samples in the fold |
| `n_features` | Number of exclusive k-mer features selected on the training fold |
| `accuracy` | Classification accuracy |
| `balanced_accuracy` | Balanced accuracy across classes |
| `f1_macro` | Macro-averaged F1 score |
| `mcc` | Matthews correlation coefficient |

## Example

```text
fold	n_train	n_test	n_features	accuracy	balanced_accuracy	f1_macro	mcc
1	32	8	60	1.000000	1.000000	1.000000	1.000000
2	32	8	60	1.000000	1.000000	1.000000	1.000000
mean				1.000000	1.000000	1.000000	1.000000
std				0.000000	0.000000	0.000000	0.000000
```
