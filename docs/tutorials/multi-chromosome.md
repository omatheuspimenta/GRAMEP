# Tutorial: several contigs

This tutorial uses a synthetic data set (`tests/data/syn_multi/`) as a stand-in until real multi-contig data is chosen. The reference contains three contigs (`chrA` 1200 bp, `chrB` 1000 bp, `chrC` 1000 bp) and 20 sample FASTA files.

## Prepare the sample directory

Copy the sample FASTA files into a directory named `genomes`:

<!-- test -->
```bash
mkdir -p genomes
cp tests/data/syn_multi/samples/*.fasta genomes/
```

## Extract exclusive k-mers

Run `get-only-kmers` and count the exclusive k-mers written to `kmers/genomes/kmers.tsv`:

<!-- test -->
```bash
gramep get-only-kmers --rpath tests/data/syn_multi/reference.fasta --spath genomes --word 21 --step 1 --save-path kmers
grep -c exclusive kmers/genomes/kmers.tsv
```

This reports 42 exclusive k-mers.

## Call mutations with windowed density

Run `get-mutations` with `--window 200` to compute mutation density in 200 bp windows:

<!-- test -->
```bash
gramep get-mutations --rpath tests/data/syn_multi/reference.fasta --spath genomes --word 21 --step 1 --window 200 --save-path results
```

## Inspect multi-contig outputs

Check the VCF contig headers, the first five columns of `mutations.tsv`, and the first five lines of `density.bedGraph`:

<!-- test -->
```bash
grep '^##contig' results/genomes/mutations.vcf
cut -f 1-5 results/genomes/mutations.tsv
head -n 5 results/genomes/density.bedGraph
```

## What to look at

- **Contig names:** Contig identifiers in all output files come from the reference FASTA headers (`chrA`, `chrB`, `chrC`). `mutations.vcf` includes one `##contig` header line per contig.
- **Coordinate systems:** Positions are 1-based in TSV (`mutations.tsv`, `per_sample.tsv`) and VCF (`mutations.vcf`). Positions are 0-based half-open in BED (`mutations.bed`, `hotspots.bed`) and bedGraph (`density.bedGraph`).
- **`--window`:** Sets the window size in bases for `density.bedGraph`. With `--window 200`, the three contigs yield 16 windows.
- **Hotspots files:** `results/genomes/hotspots.tsv` and `results/genomes/hotspots.bed` record windows tested for elevated mutation density.
