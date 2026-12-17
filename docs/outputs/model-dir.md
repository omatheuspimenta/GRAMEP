# model/

`classify` writes `model/` under `<save-path>/` containing the trained Random Forest classifier (100 trees), the selected feature k-mers, and run metadata. When `predict` loads `model.skops` with skops, it trusts only scikit-learn's decision-tree storage type; a model file holding other Python types is refused (`... contains types GRAMEP does not load: ...`).

| File | Meaning |
|---|---|
| `model.skops` | Trained Random Forest classifier serialized with skops |
| `kmers.txt` | Feature k-mers used by the classifier, one per line |
| `metadata.json` | Model format, software versions, run configuration, training sample digests, and evaluation summary |

## `metadata.json` keys

| Key | Meaning |
|---|---|
| `format` | Model format identifier (`"gramep-model/1"`) |
| `gramep_version` | GRAMEP version string |
| `sklearn_version` | scikit-learn version string |
| `skops_version` | skops version string |
| `k` | Integer k-mer length |
| `strand` | K-mer counting mode (`stranded` or `canonical`) |
| `config` | Run parameters used to count k-mers at prediction time |
| `classes` | Ordered list of class names |
| `n_features` | Number of feature k-mers in `kmers.txt` |
| `n_estimators` | Number of trees in the Random Forest (`100`) |
| `seed` | Random seed |
| `training_samples` | List of `{"id", "class", "sha1"}` entries, where `sha1` is the SHA-1 digest of the upper-case sequence |
| `evaluation` | `null` when `--evaluate none` is set; otherwise `method`, `folds`, `seed`, `mean`, `std`, `per_fold` (each `fold`, `n_train`, `n_test`, `n_features`, `metrics`), and `confusion` (rows true class, columns predicted, in `classes` order, summed over folds) |

## Example

`model/kmers.txt` (first lines):

```text
AAGAAGCCTTGAATG
AAGCCTTGAATGCAG
AAGGCACCTATGGCC
```

`model/metadata.json` (excerpt):

```json
{
  "classes": ["X", "Y"],
  "format": "gramep-model/1",
  "k": 15,
  "n_estimators": 100,
  "n_features": 60,
  "seed": 0,
  "strand": "stranded",
  "training_samples": [
    {"class": "X", "id": "s01", "sha1": "19b8f7725e0c51a2e293373458be2b6af94c1cec"}
  ]
}
```
