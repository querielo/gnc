# Coordinate recovery across gaps

[Counts](gaps_summary.csv) · [Per-row observations](gaps.json) · [Cost summary](gap_cost_summary.csv) · [Per-root costs](gap_cost.csv) · [All timings](gap_cost.json) · [Driver](scripts/benchmark_gaps.py) · [Replication](#replication)

## What changed

An isolated seed used to veto an entire span. A missed link could then propagate into later copies. The encoder now considers nonoverlapping exact root hits in order. It extends both ways in 128-base windows, checking the final full window at a row edge. Each window must contain canonical bases and match more often than both half its length and its most frequent query base. A failed test leaves a window of uncertainty. A retained run needs two disjoint exact words, including words skipped by sparse probing. Long exact copies from later records leave half a seed literal at exposed internal breaks. The parser sees no names, labels, gap sizes or divergence rates.

Only the ordinary copy and substitution instructions determine projected coordinates. Repack an old archive to obtain new links. Dense, continuous index blocks can store two-bit relative XOR masks when the full block is smaller. [Version 4](../FORMAT.md#packed-mask-extension-tag-0x05) is optional. We build the directory from the parser streams and use fast Zstandard trials for indexed edit streams. Coverage coalesces adjacent boundaries, skips unused variant lists and writes decimal fields directly. None of these shortcuts changes the coordinate report on the controlled inputs.

## Development and freeze

We reused the [earlier study](PROVENANCE.md). On its 12 variable-gap rows the previous build found 357,059 of 417,633 labels and added six incorrect assignments. The new build found 413,492 (99.01%) with zero errors. Minimum recall rose from zero to 98.0%. The 816,601 ungapped labels at 25% substitutions all remained correct.

The [discarded pilot](gap_pilot.json) lost a complete ungapped row to conflicting evidence and had a range-insertion failure on yeast. We replaced its joint decision with independent local extension. The 24 pilot roots and mouse–rat, chicken–finch and dog–cat windows consequently count as development data. The pilot JSON labels those roots `fresh`. The current report calls them `pilot`. The development alignments also exposed losses. On armadillo genes recall improved from 72.46% to 77.36% but precision fell from 99.84% to 97.96%.

We fixed the release executable (SHA-256 `541648a6647aaea3ed46681e4dd072107c498a0a051a1380d1dc8beb8de02239`) before reading the three remaining UCSC inputs or generating the final 32 roots. [Source digests](gap_whole.json) bind that build to the comparison. The split was internal. No external preregistration or independent hardware run is claimed.

## Held-out roots

Seeds 230001–230032 draw 30–60 kb roots with expected GC fraction sampled from 0.30–0.70. Each related row is mutated separately, trimmed at both ends and assigned a strand. Each breakpoint replaces 0–600 bases with 0–600 new bases. The three extra 25% controls use only insertions, only deletions or short replacements with both lengths in 1–32. We carry positions through edits independently of the parser. Correctness requires the source coordinate and strand. Recall divides correct assignments by available labels. Precision divides them by predictions.

| Challenge | Labels | Prior recall | New recall | Lowest new row | Wrong assignments, prior → new |
|---|---:|---:|---:|---:|---:|
| 1 gap, 25% | 1,457,925 | 77.80% | 99.14% | 93.76% | 0 → 0 |
| 3 gaps, 25% | 1,440,650 | 64.00% | 96.39% | 72.01% | 0 → 0 |
| 8 gaps, 25% | 1,393,677 | 29.92% | 87.42% | 59.71% | 0 → 0 |
| 3 gaps, 30% | 1,438,026 | 30.39% | 88.05% | 66.59% | 0 → 0 |
| 3 insertions | 1,467,762 | 61.60% | 96.78% | 86.82% | 0 → 0 |
| 3 deletions | 1,438,743 | 66.54% | 96.46% | 87.17% | 0 → 0 |
| 3 short replacements | 1,466,486 | 64.47% | 96.45% | 82.62% | 20 → 52 |

Every one of 224 related rows gained correct assignments. The seven rows per root are dependent. We resampled the 32 paired roots 10,000 times and recomputed pooled recall differences. The [95% percentile intervals](gap_intervals.csv) were 11.6–33.1 percentage points for one gap and 48.7–66.5 for eight. They describe the generator only. Neither parser linked any unrelated row. Precision there is undefined. Short replacements can preserve a diagonal or move it briefly enough to pass a window test. Their 52 errors give 99.9963% precision. This is a failure mode even with byte-exact reconstruction.

The first run alternated build order and timed each build once per root. We use the [six-order comparison](#cost-control) below for the reported costs.

## Held-out public alignments

We took the first million columns in UCSC net AXT order per comparison, using the [pinned 2 MiB compressed prefixes](scripts/benchmark_gaps.py). We concatenated aligned blocks in their supplied orientation, retained ten consecutive 100,000-column windows per comparison and removed gaps before encoding each pair. The two ungapped rows were uppercased, with noncanonical bases replaced by N. We checked the resulting native input byte for byte. Original AXT headers and gaps are outside that input. We scored each canonical query position against its canonical target partner when available. Windows share assemblies. The test measures agreement with an existing alignment and does not establish ancestry or whole-genome mapping accuracy.

| UCSC pair | Canonical pairs | Recall, prior → new | Precision, prior → new |
|---|---:|---:|---:|
| [Sheep and cattle](https://hgdownload.soe.ucsc.edu/goldenPath/oviAri3/vsBosTau8/) | 947,529 | 49.58 → 49.25% | 92.87 → 93.97% |
| [Macaque and baboon](https://hgdownload.soe.ucsc.edu/goldenPath/rheMac10/vsPapAnu2/) | 984,286 | 90.70 → 90.77% | 97.63 → 97.37% |
| [Rabbit and guinea pig](https://hgdownload.soe.ucsc.edu/goldenPath/oryCun2/vsCavPor3/) | 843,969 | 1.79 → 2.02% | 97.90 → 98.30% |

The synthetic gains do not generalize uniformly. In the rabbit comparison, the parser assigned only 17,315 positions. A high conditional agreement on that subset says little about the remaining columns. Report callable length with every distance.

## Cost control

The [ablation](scripts/benchmark_gap_cost.py) ran all six orderings of three builds on the 12 original mixed panels and the 32 held-out roots. Each [summary cell](gap_cost_summary.csv) gives the median of the per-root medians. Time includes process startup and output. All 792 archive round trips passed (44 roots × 3 builds × 6 orders). We verified all indexed bases with the new reader, unpacked new archives with the previous reader and required identical TSV hashes for the two builds using the new parser.

| Build | Archive kB | Index kB | Encode ms | Decode ms | Coverage and TSV ms | Export peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Original, previous | 464.8 | 372.3 | 28.0 | 5.58 | 39.3 | 18.2 |
| Original, parser only | 475.1 | 390.2 | 28.9 | 5.61 | 40.0 | 18.2 |
| Original, complete | 241.3 | 156.8 | 23.3 | 4.28 | 21.3 | 14.9 |
| Held out, previous | 255.2 | 164.9 | 17.1 | 3.85 | 18.8 | 11.5 |
| Held out, parser only | 379.2 | 294.7 | 24.1 | 4.93 | 33.3 | 17.1 |
| Held out, complete | 185.8 | 106.9 | 19.4 | 3.50 | 17.1 | 13.8 |

On the held-out roots the complete build used 27% fewer bytes and took 13% longer to encode than the previous release. Median peak encoding memory rose from 10.5 to 11.9 MiB. Relative to the parser alone, the full version saved 51% of the bytes and 20% of the encoding time. The ablation isolates the parser from the remaining changes as a group. The [older build without seed recovery](PROVENANCE.md) still used fewer bytes on these panels and recovered no 25% ungapped coordinates.

## Interval checks

[Whole assemblies](gap_whole.csv) · [Raw observations](gap_whole.json) · [Sketch checks](gap_whole_sketch.csv) · [Six collections](gap_ranges.csv) · [Raw observations](gap_ranges.json) · [Sketch checks](gap_ranges_sketch.csv)

On the two whole fly assemblies from the [previous study](PROVENANCE.md#whole-assemblies), GNC grew from 59.25 to 59.39 MB. AGC used 61.96 MB. With one worker and 1,000 intervals, GNC took 13.6 ms warm and 45.0 ms cold, compared with 13.4 and 43.3 ms previously. The faster AGC configuration took 700.4 and 732.2 ms. Plain FASTA won the short cold batch. Setup, memory and quartiles are in the linked tables.

A [clean same-host repetition](gap_whole_repeat.csv) reproduced the binaries, archives and coordinate counts. The 1,000-interval medians rose to 38.0 and 120.4 ms for GNC, 37.0 and 93.6 ms for the previous release and 887.0 and 973.1 ms for AGC. The [raw observations](gap_whole_repeat.json) and [sketch results](gap_whole_repeat_sketch.csv) remain separate. Other suites ran concurrently, which limits timing comparisons across runs.

Across the six earlier collections, all 864 ordered interval batches and 108 indexed sketches agreed. The preceding GNC executable read the current files in the compatibility trial. GNC had lower medians in 24 of 24 settings against both AGC configurations, 23 against plain indexed FASTA and 12 against the previous GNC. These medians include startup and output for the specified batches. Archive size increased on all six, from 137,235,534 to 140,266,225 bytes overall (+2.2%). Default AGC used 117,891,270 bytes. These results rule out a general size or latency improvement.

## Replication

On Linux use CMake, GCC with C++20, GNU patch, Python 3.11+, curl, zlib, Zstandard, AGC 3.2.5, samtools and bgzip 1.22.1. Run from a clean checkout.

```sh
bash benchmarks/scripts/replicate_provenance.sh
bash benchmarks/scripts/replicate_ranges.sh
```

The [manual workflow](../.github/workflows/replication.yml) runs the first script. It builds all three executables, checks downloads and writes host information and new JSON and CSV files under `build/replication.*/results/`. The second script covers the six earlier range inputs separately. The [reverse patch](scripts/prior_gaps.patch) is applied in a temporary build tree. Existing observations stay untouched. Linux and Windows on one machine do not constitute independent hardware replication.
