# GRAMEP Workflows

Minimal Snakemake and Nextflow (DSL2) workflows that run `gramep get-mutations`
once per sample class.

## Prerequisites

`gramep` must be installed and available on `PATH`.

## Snakemake

Run on the `syn_snp` example from the repository root:

```bash
snakemake -s workflows/snakemake/Snakefile --cores 2
```

By default, the workflow reads `workflows/snakemake/config.yaml`. Pass
`--configfile <path>` or `--config key=value` to override parameters.

## Nextflow (DSL2)

Run on the `syn_snp` example from the repository root:

```bash
nextflow run workflows/nextflow/main.nf \
    --reference tests/data/syn_snp/reference.fasta \
    --samples tests/data/syn_snp/variant.fasta \
    --word 15
```

Optional parameters: `--outdir` (default `results`) and `--extra` (default `''`).

## Outputs

For each sample class `<class>` (e.g., `variant` for `variant.fasta`), each
workflow produces `<outdir>/<class>/` containing the 14 per-class output files:

- `mutations.vcf`
- `mutations.tsv`
- `mutations.bed`
- `per_sample.tsv`
- `kmers.tsv`
- `threshold.tsv`
- `structural_signals.tsv`
- `density.bedGraph`
- `hotspots.tsv`
- `hotspots.bed`
- `consensus.fasta`
- `stability.tsv`
- `run.json`
- `report.html`
