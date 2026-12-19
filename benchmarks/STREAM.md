# Earlier parallel sketches from packed records

The [six-collection run](current_stream.json) and [summary](current_stream.csv) predate [local gap recovery](GAPS.md). Direct scans at k = 21 were faster in 30 of 36 pairs and by median on five of six collections. On ScRAP, reconstruction took 68 ms versus 92 ms for direct access. The six single k = 45 comparisons all favored reconstruction. All ordered sketch hashes agreed. The tables below preserve the previous parser comparison.

[Raw trials](stream.json) · [Quartiles and peak RSS](stream_summary.csv)

We measured **plain pack** archives without interval indexes. At k = 21 and s = 1,000, direct access reduced median sketch time by 54% on Col-0 and 34% on scurvygrass relative to full decoding. In both cases the direct method was faster in all six paired orders. On ScRAP the difference was only 4 ms with four direct wins. Other suites ran concurrently, so small differences have little weight.

| Collection | Records | Full ms | Prior ms | Direct ms | Full MiB | Prior MiB | Direct MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Col-0 | 130 | 1,339.7 | 703.5 | 610.6 | 713.3 | 90.0 | 89.8 |
| Scurvygrass | 869 | 3,738.4 | 2,344.9 | 2,467.2 | 1,101.7 | 326.2 | 326.2 |
| Yeast | 469 | 1,185.7 | 466.7 | 458.5 | 793.1 | 158.0 | 157.9 |
| ScRAP | 237 | 99.2 | 96.6 | 95.0 | 45.0 | 21.0 | 21.0 |
| Worm | 496 | 1,194.2 | 736.9 | 701.5 | 652.0 | 106.6 | 106.7 |
| Spurge | 37 | 28.0 | 15.0 | 14.7 | 21.1 | 6.7 | 6.6 |

At k = 45 and s = 127 the sequential packed path was slower than full decoding in each of six single comparisons. The scurvygrass pair took 12.20 versus 2.37 seconds. For indexed archives see [the separate range and sketch experiment](RANGES.md).

## What changed

The packed reader indexes instruction starts and the range each record contributes to future copies. It builds fragment maps only for those source rows. Other rows read immutable sources and send symbols straight to the rolling hash. Each worker writes to a fixed output slot. The rule depends on the archive grammar and word width. There are no learned cutoffs, species switches, stored sketches or new user settings.

For k above 31, a partially admitted first row or a longer tandem motif, the reader still scans packed symbols directly, in sequence. Fragmented sources may use substantial memory. The [query contract](../paper/query_definitions.md#zero-decode-contract) lists which commands require reconstruction.

## Measurements

- **Full** uses the reconstruction control. It expands records, then uses the same hash code and record scheduler as **Direct**. Both use up to eight hashing workers, limited by hardware and record count. **Prior** is the preceding block-index build. It already parallelized scans of plain packed archives.
- The [driver](scripts/benchmark_stream.py) requires identical native archives, no extensions and the expected execution path. Both packed readers run with `--zero-decode`. Each of the six orders runs once per collection. A SHA-256 pass warms the file before each trial. The [parent process](scripts/measure_process.c) times fork through exit including CRC and output, then records peak RSS with `wait4`. Digest comparisons run outside the timer.
- These are technical repeats on a shared Core Ultra 9 275HX under WSL2. Reductions compare medians. All observations are included. The results describe warm files on one host.
- We developed on the two plant assemblies and reused the earlier yeast and ScRAP inputs. The rerun also reused worm and spurge. The [QUAST-LG worm data](https://zenodo.org/records/1163382) contribute all contigs from Canu, FALCON, Flye and MaSuRCA, excluding reference and upper bound. These are four assemblies of the same organism. We removed alignment dashes from the 37 [Euphorbia jolkinii plastomes](https://zenodo.org/records/11056291). Neither collection supplies independent biological replicates for a statistical test.
- Each collection uses uppercase, single-line FASTA records named by position. All six standardized inputs round-tripped byte for byte. The [FASTA oracle](../tests/test_stream.py) checked all lengths, base counts, GC fractions and BED3 N runs against the corresponding GNC commands. Default sketches agreed in all 108 runs. One additional direct/full pair per collection also matched at each of (17, 1501) and (45, 127). The full and packed implementations share hash arithmetic. Small tests use an independent numerical oracle.
