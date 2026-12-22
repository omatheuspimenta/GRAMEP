# Tutorial: SARS-CoV-2 lineages

## Goal

Identify lineage-specific mutations in SARS-CoV-2 Alpha and Delta genomes relative to the Wuhan reference, and find mutations shared between the two lineages.

## Data

All input files are in the repository:

- Reference genome: `data/reference/SARS-CoV2_wuhan_refseq.fasta`
- GFF3 annotation: `data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff`
- Sample sets: `data/VOCs/Alpha.fasta` and `data/VOCs/Delta.fasta`

Each FASTA file under `data/VOCs/` holds multiple genomes of one lineage. Each sequence record is treated as a sample.

## Run `get-mutations`

Run `get-mutations` on Alpha and Delta with `--word 15` and `--step 1`. Passing `--apath` annotates called variants with gene and product fields.

<!-- test -->
```bash
gramep get-mutations --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta --spath data/VOCs/Alpha.fasta --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff --word 15 --step 1 --save-path results
gramep get-mutations --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta --spath data/VOCs/Delta.fasta --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff --word 15 --step 1 --save-path results
```

Inspect the first five lines of `results/Alpha/mutations.tsv`:

<!-- test -->
```bash
head -n 5 results/Alpha/mutations.tsv
```

## Find shared mutations

Run `get-intersection` across all class directories under `results/` and inspect `results/intersections.tsv`:

<!-- test -->
```bash
gramep get-intersection --save-path results --selection ALL
cat results/intersections.tsv
```

## What to look at

- **Summary table:** Printed at the end of each `get-mutations` run. For Alpha, it reports 51 samples, an entropy threshold of 51, 380 exclusive k-mers, 25 SNPs, and 4 deletions.
- **`mutations.tsv` columns:** Contains `contig`, `pos`, `ref`, `alt`, `type`, `n_samples`, `n_total`, `fraction`, `n_kmers`, `gene`, `feature_type`, `product`, and `aa_change`. Because `--apath` was provided, `gene`, `feature_type`, `product` and `aa_change` are filled (for example `ORF1ab`, `CDS`, `ORF1ab polyprotein`, `ORF1ab:T1001I`).
- **`report.html`:** Self-contained HTML reports are written to `results/Alpha/report.html` and `results/Delta/report.html` with summary tables and figures.
- **Shared mutations:** `results/intersections.tsv` has columns `classes`, `n`, and `mutations`, alongside `results/intersections.png`. The `Alpha-Delta` row lists 3 shared mutations, including `NC_045512.2:23403A>G` (the spike D614G change).

## Optional: automatic k selection

Use `--word auto` to select k-mer length automatically from the input sequences:

```bash
gramep get-mutations --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta --spath data/VOCs/Alpha.fasta --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff --word auto --step 1 --save-path results --force
```
