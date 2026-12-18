# Warm FASTA access

The [first run](access.json) and [repeat](access_repeat.json) use a plain packed archive. See [indexed GNC](NATIVE_ACCESS.md) for the optional directory. Times are medians in milliseconds on a shared machine. All intervals were checked for identical ordered sequence content.

## Open readers

Each pair gives GNC / pysam. Open handles amortize setup across batches.

| Collection | Batch | First | Repeat |
|---|---|---:|---:|
| Toad | 32x50 | 0.06 / 0.10 | 0.05 / 0.10 |
| Toad | 1000x500 | 5.13 / 5.36 | 6.91 / 5.22 |
| Col-0 | 32x50 | 0.05 / 0.11 | 0.07 / 0.18 |
| Col-0 | 1000x500 | 3.98 / 7.84 | 10.31 / 33.19 |
| Yeast | 32x50 | 0.09 / 0.15 | 0.05 / 0.12 |
| Yeast | 1000x500 | 6.25 / 18.68 | 5.89 / 16.26 |

## CLI wall time

Each CLI process opens its input and writes FASTA. The first run compares samtools or bedtools with plain GNC and a separate twoBit export. The export costs additional storage.

| Collection | Batch | Command | Reference | Plain GNC | twoBit |
|---|---|---|---:|---:|---:|
| Toad | 32x50 | faidx | 2.22 | 4.01 | 2.57 |
| Toad | 32x50 | bed | 3.19 | 4.40 | 2.92 |
| Toad | 1000x500 | faidx | 5.74 | 7.44 | 3.64 |
| Toad | 1000x500 | bed | 11.47 | 7.12 | 4.02 |
| Col-0 | 32x50 | faidx | 2.19 | 932.03 | 2.15 |
| Col-0 | 32x50 | bed | 2.45 | 804.73 | 2.02 |
| Col-0 | 1000x500 | faidx | 9.90 | 869.60 | 4.37 |
| Col-0 | 1000x500 | bed | 17.23 | 883.43 | 6.19 |
| Yeast | 32x50 | faidx | 2.66 | 180.65 | 2.86 |
| Yeast | 32x50 | bed | 3.16 | 167.53 | 2.89 |
| Yeast | 1000x500 | faidx | 16.71 | 158.50 | 7.74 |
| Yeast | 1000x500 | bed | 23.98 | 179.47 | 7.56 |

## Reproduce

Use the [release inputs](README.md) and `measure_process` on PATH alongside the portable Release build, samtools 1.22.1 and bedtools 2.31.1. Install pysam 0.24.1. The small directory supplies the independent toad data and the large directory supplies the three plant assemblies and 30 yeast assemblies.

```sh
python3 -B benchmarks/scripts/benchmark_access.py --small "$SMALL" --large "$LARGE" \
    --lib build/libgnc.so --output build/access.json

```

The driver reuses the established normalized, unwrapped FASTA fixtures. It draws records uniformly with replacement, then valid starts uniformly within the record, truncating widths for short records. Seed 731 is fixed. BED strands alternate. One warm-up precedes six timed passes with rotated CLI order and alternating reader order. CLI results store milliseconds, peak KiB and output SHA-256. Reader results are compared with pysam on every pass.

This was a shared WSL2 host with warm filesystem caches. Short process timings are sensitive to host load. The cohorts appeared in earlier benchmarks. The implementation uses no dataset checks, learned parameters or cached answers. Repeat on other hardware and unseen workloads before generalizing.
