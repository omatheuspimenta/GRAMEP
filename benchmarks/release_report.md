# GRAMEP Release Gate Report

- Date (UTC): 2026-12-15T06:11:02Z
- Commit: 4a824b9
- Kernel: Linux 7.2.15-76070215-generic x86_64
- CPU: 12th Gen Intel(R) Core(TM) i5-1235U
- Cores: 12
- Memory: 16049036 kB
- uv: uv 0.13.6 (x86_64-unknown-linux-gnu)
- cargo: cargo 1.99.1 (5f94df478 2026-08-27)

| Gate | Requirement | Result | Details |
|---|---|---|---|
| R1 | all gates of 0.5 on a clean clone | PASS | G1=pass G2=pass G3=pass G4=pass G5=pass |
| R2 | fixtures: every expected value of section 2 reproduced through the CLI | PASS | 12 passed in 17.40s |
| R3 | laptop: wall time and peak RSS not above v1.3.0 | PASS | VOCs: v1.3.0 wall=20.757s rss=344408KB; current wall=8.587s rss=268080KB; paper lineage files not run |
| R4 | simulated substitutions and indels: precision and recall reported; substitution recall not below v1.3.0 | PASS | legacy_recall=0.900 new_recall=0.960; SNP P=1.0000 R=1.0000; indel P=1.0000 R=1.0000 |
| R5 | determinism: two full runs byte-identical with SOURCE_DATE_EPOCH | PASS | two Alpha runs byte-identical (SOURCE_DATE_EPOCH=0) |
| R6 | peak temporary disk and peak RSS reported for every benchmark | PASS | 15/15 numeric (max_rss_bytes=245608448, max_tmp_bytes=0); bench.sh max_rss_kb: v1.3.0=344408KB, current=268080KB |
| R7 | cargo test count and Python test count not lower than at the previous milestone | PASS | cargo=291 (>=290), pytest=234 (>=157) vs M10 |

## R3 benchmark

VOCs (`data/VOCs`, 3 runs):

```text
version     total_wall_s    max_rss_kb
v1.3.0            20.757        344408
current            8.587        268080
PASS
```

Paper lineage files were not run.

## R4 accuracy

### Simulated substitutions and indels (`simulate_accuracy.py`)

| seed | kind | truth | reported | precision | recall |
|---|---|---|---|---|---|
| 1 | SNP | 10 | 10 | 1.0000 | 1.0000 |
| 1 | indel | 10 | 10 | 1.0000 | 1.0000 |
| 2 | SNP | 10 | 10 | 1.0000 | 1.0000 |
| 2 | indel | 10 | 10 | 1.0000 | 1.0000 |
| 3 | SNP | 10 | 10 | 1.0000 | 1.0000 |
| 3 | indel | 10 | 10 | 1.0000 | 1.0000 |
| 4 | SNP | 10 | 10 | 1.0000 | 1.0000 |
| 4 | indel | 10 | 10 | 1.0000 | 1.0000 |
| 5 | SNP | 10 | 10 | 1.0000 | 1.0000 |
| 5 | indel | 10 | 10 | 1.0000 | 1.0000 |
| all | SNP | 50 | 50 | 1.0000 | 1.0000 |
| all | indel | 50 | 50 | 1.0000 | 1.0000 |

### Simulated comparison (`compare_callers.py`)

| seed | legacy reported | legacy precision | legacy recall | new reported | new precision | new recall |
|---|---|---|---|---|---|---|
| 1 | 10 | 1.000 | 1.000 | 10 | 1.000 | 1.000 |
| 2 | 7 | 1.000 | 0.700 | 8 | 1.000 | 0.800 |
| 3 | 9 | 1.000 | 0.900 | 10 | 1.000 | 1.000 |
| 4 | 10 | 1.000 | 1.000 | 10 | 1.000 | 1.000 |
| 5 | 9 | 1.000 | 0.900 | 10 | 1.000 | 1.000 |
| all | 45 | 1.000 | 0.900 | 48 | 1.000 | 0.960 |

## R6 resources

| class | wall_seconds | peak_rss_bytes | peak_tmp_bytes |
|---|---|---|---|
| Alpha | 0.301 | 245608448 | 0 |
| Beta | 0.22 | 244449280 | 0 |
| Delta | 0.225 | 244580352 | 0 |
| Gamma | 0.211 | 244977664 | 0 |
| Omicron | 0.206 | 244019200 | 0 |

`bench.sh` max_rss_kb: v1.3.0=344408KB, current=268080KB

Version stays 1.3.0. Release needs the maintainer's sign-off (T11.7); large-genome benchmarks with real data are pending.
