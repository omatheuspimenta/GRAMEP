# Output files

GRAMEP writes per-class outputs under `<save-path>/<class>/` and cross-class comparison outputs under `<save-path>/`. `classify` and `predict` write under `<save-path>/`.

| File | Command | Content |
|---|---|---|
| [`mutations.vcf`](mutations-vcf.md) | `get-mutations` | Called SNPs and indels in VCF 4.3 format |
| [`mutations.tsv`](mutations-tsv.md) | `get-mutations` | Called variants with sample counts and GFF3 annotations |
| [`mutations.bed`](mutations-bed.md) | `get-mutations` | Called variants as 0-based BED intervals |
| [`per_sample.tsv`](per-sample-tsv.md) | `get-mutations` | One row per sample and called variant |
| [`kmers.tsv`](kmers-tsv.md) | `get-only-kmers`, `get-mutations` | All counted k-mers with class labels |
| [`threshold.tsv`](threshold-tsv.md) | `get-only-kmers`, `get-mutations` | Entropy curve across distinct k-mer count values |
| [`structural_signals.tsv`](structural-signals-tsv.md) | `get-mutations` | Placed and unplaced structural signals |
| [`density.bedGraph`](density-bedgraph.md) | `get-mutations` | Windowed mutation density per kilobase |
| [`hotspots.tsv`](hotspots-tsv.md) | `get-mutations` | Merged hotspot islands with Poisson and NB q-values |
| [`hotspots.bed`](hotspots-bed.md) | `get-mutations` | Hotspot intervals and confidence labels |
| [`consensus.fasta`](consensus-fasta.md) | `get-mutations` | Reference sequence with majority variants applied |
| [`stability.tsv`](stability-tsv.md) | `get-only-kmers`, `get-mutations` | Subsampling stability replicates and Jaccard index |
| [`run.json`](run-json.md) | `get-only-kmers`, `get-mutations` | Run metadata, parameters, input digests, and counts |
| [`report.html`](report-html.md) | `get-mutations` | Self-contained HTML summary report |
| [`plots/`](plots.md) | `get-mutations` | Static SVG figures and their underlying TSV tables |
| [`intersections.tsv`](intersections-tsv.md) | `get-intersection` | Shared mutations across classes and UpSet plot |
| [`model/`](model-dir.md) | `classify` | Trained classifier directory |
| [`evaluation.tsv`](evaluation-tsv.md) | `classify` | Per-fold cross-validation metrics |
| [`predictions.tsv`](predictions-tsv.md) | `predict` | Predicted class per sample |

## Coordinate conventions

- **TSV and VCF:** Positions (`pos`, `POS`, `pos1`, `pos2`) are 1-based.
- **BED and bedGraph:** Intervals (`start0`, `end0`) are 0-based half-open (`[start0, end0)`).
- **Indels:** Indels follow VCF style and include the preceding reference base. For example, a deletion of `ACG` after `C` at 1-based position 999 is written as `pos 999, ref CACG, alt C, type DEL` in TSV and VCF, and as `998 1002 CACG>C` in `mutations.bed`.

## TSV conventions

- Tab-separated (`\t`) with `\n` line endings.
- UTF-8 encoded, with one header line and no index column.
- No quoting is applied to field values.
