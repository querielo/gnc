# Indexed FASTA ranges before seed recovery

This page records the original index study. See the [current interval and whole-assembly results](GAPS.md#interval-checks) and the [intermediate parser study](PROVENANCE.md) for subsequent measurements.

[Trial data](ranges.json) · [Timings, quartiles, memory and storage](ranges_summary.csv) · [Driver](scripts/benchmark_ranges.py) · [Replication script](scripts/replicate_ranges.sh)

The six indexed GNC archives shrank from **207.0 to 136.6 MB** combined. Default AGC used **117.9 MB**. Indexed GNC used fewer bytes on yeast, toad and the nematode pair, and more on Col-0, worm and the fly pair. All six were known workloads. MB is decimal and MiB is binary. These are whole archives with their retrieval metadata.

## Where the bytes went

| Collection | Prior GNC bytes | GNC bytes | AGC bytes | GNC saving vs prior | Index bytes, prior → current |
|---|---:|---:|---:|---:|---:|
| Toad | 63,840 | 35,636 | 36,066 | 44.2% | 43,630 → 14,457 |
| Fly pair | 3,221,980 | 2,707,588 | 1,840,176 | 16.0% | 1,649,406 → 1,139,382 |
| Nematode pair | 2,918,105 | 2,433,302 | 2,454,477 | 16.6% | 89,678 → 40,106 |
| Col-0 | 71,421,204 | 52,788,423 | 35,818,743 | 26.1% | 32,821,666 → 19,445,123 |
| Yeast | 76,785,079 | 43,909,588 | 49,598,994 | 42.8% | 5,521,895 → 2,068,430 |
| Worm | 52,629,615 | 34,769,817 | 28,142,814 | 33.9% | 26,454,016 → 8,426,895 |

The indexed parser now searches the first record for repeats, allows up to 512 MiB of earlier bases and requires a score of 64 to start or resume a copy. That score budgets two eight-byte descriptors at four packed bases per byte. Actual lengths vary, so this is a heuristic. There are no accession checks or per-input overrides. The change can alter copy provenance. Plain packing retains its previous parse.

The [new directory](../FORMAT.md#native-interval-index) stores up to 64 resolved spans per block, predicts two source positions and uses the narrowest word covering every block end and offset. Homopolymers point directly to one symbol. Sparse mapped requests still use the same 128 KiB read-ahead rule. The indexed short-word sketch path visits these spans in order without expanding a row map.

### Controls

[Parse-only trial](parse.json) · [AGC settings and two additional inputs](sizes.json)

The [parse-only control](scripts/benchmark_parse.py) gives the prior writer just the new parser. Its native payload must match the new archive byte for byte. The remaining difference isolates the directory and its framing. The [second AGC configuration](scripts/benchmark_sizes.py) uses the earlier specialist benchmark settings `-s 150000 -b 128` on the same input files. These controls measure bytes, with no claims about latency at the second setting.

| Collection | Parse only | Indexed GNC | Default AGC | Large-segment AGC |
|---|---:|---:|---:|---:|
| Toad | 52,603 | 35,636 | 36,066 | 36,067 |
| Fly pair | 2,829,587 | 2,707,588 | 1,840,176 | 1,761,058 |
| Nematode pair | 2,446,597 | 2,433,302 | 2,454,477 | 2,447,175 |
| Col-0 | 56,924,131 | 52,788,423 | 35,818,743 | 35,356,582 |
| Yeast | 44,438,319 | 43,909,588 | 49,598,994 | 49,634,332 |
| Worm | 35,672,375 | 34,769,817 | 28,142,814 | 29,506,426 |
| Spurge | — | 106,819 | 44,163 | 43,694 |
| ScRAP | — | 1,311,808 | 547,003 | 479,759 |

The two extra size tests use the [previously standardized inputs](STREAM.md) for [37 spurge plastomes](https://zenodo.org/records/11056291) and [237 ScRAP mitochondrial genomes](https://zenodo.org/records/13855346). We chose them after freezing this encoder and kept the toad file split for AGC. Both favored AGC. Switching AGC settings changed no size ranking against GNC. The small toad and nematode margins warrant caution. These results describe the tested archive layouts and options.

## Matched repeat under shared load

The [new run](ranges_summary.csv) used the same six inputs, interval lists and binaries as the [first run](ranges_first.json). Every archive size matched. The first run timed queries separately. The repeat overlapped other suites. Both ran on the same host and all 1,728 batches passed. Each comparison uses the median of six trials per method. The counts give equal weight to each input, batch size and cache state.

| GNC had a lower median than | [First run](ranges_first.csv) | [Repeat](ranges_summary.csv) |
|---|---:|---:|
| Faster of two AGC settings | 24/24 | 24/24 |
| BGZF | 24/24 | 24/24 |
| Plain FASTA | 21/24 | 21/24 |
| Prior GNC | 22/24 | 18/24 |

For 1,000 warm requests the six GNC medians spanned 2.50–4.86 ms initially and 2.80–7.47 ms on repeat. The three losses against plain FASTA in both runs were short cold batches on Col-0, yeast and worm. Indexed sketches were faster than the prior build on all six inputs [on repeat](ranges_summary_sketch.csv). This is within-host variation. The two runs cannot establish hardware independence.

## First run, interval latency

Each cell gives **prior GNC / current GNC / faster AGC median**, in milliseconds. The [CSV](ranges_first.csv) includes both AGC settings for retrieval, samtools FASTA and BGZF, quartiles, throughput and peak RSS.

| Collection | 32 cold | 32 warm | 1,000 cold | 1,000 warm |
|---|---:|---:|---:|---:|
| Toad | 1.59 / 1.45 / 2.51 | 1.20 / 1.18 / 1.93 | 3.16 / 2.81 / 9.60 | 2.83 / 2.50 / 10.20 |
| Fly pair | 4.62 / 4.35 / 8.57 | 2.27 / 2.16 / 6.24 | 7.92 / 7.47 / 97.99 | 5.36 / 4.86 / 97.07 |
| Nematode pair | 3.67 / 3.10 / 47.03 | 1.40 / 1.36 / 44.05 | 4.55 / 4.38 / 813.54 | 2.73 / 2.75 / 767.17 |
| Col-0 | 11.98 / 9.98 / 10.45 | 1.62 / 1.50 / 3.89 | 43.20 / 31.16 / 49.03 | 4.31 / 4.10 / 30.55 |
| Yeast | 17.54 / 13.89 / 179.68 | 1.75 / 1.92 / 163.21 | 50.14 / 27.85 / 3699.49 | 5.56 / 4.43 / 3778.84 |
| Worm | 15.96 / 11.17 / 20.22 | 1.74 / 1.68 / 4.80 | 31.91 / 21.78 / 58.14 | 5.56 / 4.67 / 50.86 |

GNC had lower medians than both AGC query settings in 24 of 24 comparisons. The short cold Col-0 quartiles overlap. For small cold batches samtools on plain FASTA was faster on all three large collections. The high yeast AGC times apply to this CLI workload and sample layout.

The current GNC reader improved 22 of 24 medians. Warm yeast at 32 requests rose by 0.17 ms and warm nematode at 1,000 by 0.02 ms. Both interquartile ranges overlap their prior values. These six trials cannot establish noninferiority. On Col-0, yeast and worm, median peak RSS for 1,000 cold requests fell from 31.6, 38.7 and 44.5 MiB to 25.9, 29.5 and 33.9 MiB. Packing cost more memory on those inputs, rising from 916, 1,059 and 803 MiB to 1,103, 1,180 and 1,066 MiB.

## First run, sketches on indexed archives

The [sketch summary](ranges_first_sketch.csv) compares **prior reader on prior archive / prior reader on new archive / new reader on new archive**. The middle control skips the new optional index and walks the same packed core. Each command used `sketch --zero-decode -k 21 -s 1000` with warm files in all six method orders. All 108 outputs matched within each input. Median time and peak RSS fell on each input against both controls. Longer words still use the general structural reader.

| Collection | Median ms | Median peak MiB |
|---|---:|---:|
| Toad | 5.31 / 4.97 / 3.88 | 6.24 / 6.04 / 5.89 |
| Fly pair | 143.44 / 135.95 / 111.59 | 36.94 / 34.08 / 24.03 |
| Nematode pair | 20.97 / 23.33 / 19.58 | 11.55 / 11.11 / 10.14 |
| Col-0 | 394.68 / 596.13 / 225.85 | 121.16 / 255.14 / 56.73 |
| Yeast | 329.91 / 290.45 / 246.04 | 163.16 / 108.82 / 90.22 |
| Worm | 443.88 / 417.88 / 266.24 | 131.98 / 133.20 / 66.15 |

## Inputs and protocol

- The initial development inputs were [toad mitochondria](https://zenodo.org/records/14044209), [three Col-0 assemblies](https://zenodo.org/records/21628285) and [30 yeast assemblies](https://zenodo.org/records/19046865). Input digests and intervals match the [previous cache trials](cache.json).
- The previous reader was also tested on [four complete worm assemblies](https://zenodo.org/records/1163382), previously used for sketches, and two assembly pairs. The latter use the first 5,000,000 bases in FASTA order per assembly, retaining contig boundaries and clipping the last contig. Each pair is a 10 Mb sample. The [input driver](scripts/range_inputs.py) checks SHA-256 on the first 2 MiB of each compressed UCSC file before extracting those bases. The pairs are partial assemblies and do not represent population samples.
- The fly pair combines [droYak2](https://hgdownload.soe.ucsc.edu/goldenPath/droYak2/bigZips/) from Washington University in St. Louis and [droEre1](https://hgdownload.soe.ucsc.edu/goldenPath/droEre1/bigZips/) from Agencourt. The nematode pair uses [cb3](https://hgdownload.soe.ucsc.edu/goldenPath/cb3/bigZips/) from Washington University and the Sanger Institute, and [caeRem3](https://hgdownload.soe.ucsc.edu/goldenPath/caeRem3/bigZips/) from Washington University. Source sequences are excluded from this package.
- Every tool received the same uppercase standardized records with unique IDs. AGC used one file per assembly and the earlier concatenated-genome setup for toad. AGC 3.2.5 used one build worker and 12 query workers with and without prefetch (`-p`). GNC range extraction used one worker. AGC received zero-based inclusive coordinates as arguments. GNC and samtools 1.22.1 read equivalent one-based inclusive ranges from a file. All wrote FASTA wrapped at 60 columns.
- We sampled records uniformly with replacement, then valid starts uniformly within the selected record, seed 731. A short contig contributes its full length. Six balanced method orders per batch and state ran on a Core Ultra 9 275HX under WSL2. Each process opened its own files. We read or evicted the data and index pages on ext4 and checked guest residency before each trial. The runs do not control host and device caches. Build times and peak RSS are single observations, separate from queries. Other processes shared this host during some builds. The first run timed range and sketch comparisons separately.
- All 864 ordered sequence batches matched samtools. The AGC comparison ignores differing FASTA headers and wrapping. The remaining methods also match the complete reference output bytes. All archives recovered the standardized inputs byte for byte. Original-download layout preservation is tested separately.

## Sensitivity to workload

[Driver](scripts/benchmark_readahead.py) · [Raw trials](readahead.json) · [Summary](readahead_summary.csv)

A second seed (15241) sampled uniformly over valid 200-base starts, weighting longer contigs more heavily. We ran the prior reader on the prior archive (`prior`), current reader on the prior archive (`compat`) and current reader on the new archive (`indexed`) in all six orders for 8, 128 and 2,048 requests per large collection. All 162 cold trials matched the complete samtools FASTA bytes. The indexed median was lower in all nine settings. The [first run](readahead_first.json) found improvements in [all nine](readahead_first.csv).

## Repeat on a second host

On x86-64 Linux, use the [build dependencies](../README.md#build), Python 3.11+, GNU patch, curl, AGC 3.2.5, samtools and bgzip 1.22.1. Put the tools on PATH and use disk-backed `/var/tmp` with several GiB free. From the repository root run

```sh
GNC_HISTORICAL=1 bash benchmarks/scripts/replicate_ranges.sh
```

The script rebuilds the prior reader, the current reader and the parse-only control, using the [reverse patch](scripts/prior_index.patch) only on an isolated source copy. It downloads missing fixtures to `external/` or an existing `GNC_DATA` directory. Two additional files support the shared toad loader. The last two controls rebuild the parse-only archives and run AGC with larger segments. Source digests are checked before use. The script writes `host.txt`, raw JSON and verified CSV files under a fresh `build/ranges.*` directory. Keep each machine's results separate. Compare the same input, method, batch and state across hosts. The published observations come from one physical machine.
