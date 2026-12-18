# Native range access

The [warm trials](native_access.json) compare plain GNC with indexed GNC in fresh processes. Reference times are samtools for faidx and bedtools for strand-aware BED queries. Each cell gives the median of six trials in milliseconds. Batch labels give the number of requests and maximum bases per request.

| Collection | Batch | Command | Reference | Plain GNC | Indexed GNC |
|---|---|---|---:|---:|---:|
| Toad | 32x50 | faidx | 1.99 | 3.37 | 2.05 |
| Toad | 32x50 | bed | 2.26 | 3.07 | 1.86 |
| Toad | 1000x500 | faidx | 5.32 | 7.07 | 3.68 |
| Toad | 1000x500 | bed | 9.79 | 6.97 | 3.88 |
| Col-0 | 32x50 | faidx | 2.84 | 1255.88 | 3.51 |
| Col-0 | 32x50 | bed | 3.52 | 1020.24 | 3.16 |
| Col-0 | 1000x500 | faidx | 18.17 | 1910.36 | 9.15 |
| Col-0 | 1000x500 | bed | 20.63 | 1155.37 | 8.35 |
| Yeast | 32x50 | faidx | 2.68 | 164.35 | 3.11 |
| Yeast | 32x50 | bed | 4.02 | 150.92 | 2.89 |
| Yeast | 1000x500 | faidx | 17.11 | 163.23 | 7.60 |
| Yeast | 1000x500 | bed | 22.19 | 166.32 | 7.01 |

## Same intervals with verified cache state

The [cache trials](cache.json) and [summary](cache_summary.csv) cover the same intervals with guest residency checks, including BGZF. The [six-collection comparison](RANGES.md) adds AGC, the previous GNC build and a second workload. The timings are separate runs.

## Reproduce

Use the [release fixtures](README.md), a portable Release build, `measure_process`, samtools 1.22.1, bedtools 2.31.1 and bgzip on PATH. Set `SMALL` and `LARGE` to the input directories (both can be `external` after the release downloads). The cache experiment requires Linux and disk-backed `/var/tmp`. The last command checks the replication against the published regions and output digests and writes `build/cache.csv`. Omit `--input` to regenerate the published tables.

~~~sh
mkdir -p build
python3 -B benchmarks/scripts/benchmark_native_access.py \
    --small "$SMALL" --large "$LARGE" --output build/native_access.json
python3 -B benchmarks/scripts/benchmark_cache.py \
    --small "$SMALL" --large "$LARGE" --output build/cache.json
python3 -B benchmarks/scripts/summarize_cache.py --input build/cache.json
~~~

The small input directory supplies the toad study. The large directory supplies three Col-0 assemblies and 30 yeast assemblies. The driver validates source digests, uses the same normalized FASTA for all tools and verifies the recovered FASTA byte for byte from both GNC archives. It samples records uniformly with replacement and draws valid starts uniformly within the selected record with seed 731. Short records give shorter intervals. BED6 strands alternate.

In the original comparison, one warm-up precedes six timed passes with rotated tool order. Indexed FASTA starts with an existing FAI. GNC starts with the archive built for that method. Windows uses a buffered payload reader. These measurements used the Linux mapped reader under WSL2. Cache state, host load and output dominate some short batches. The archive contains spans for the full input, independent of which intervals the benchmark selects.
