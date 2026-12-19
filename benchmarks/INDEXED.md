# Paired indexed-access experiment

See the [release results and replay instructions](README.md).

The [results](indexed_summary.csv) compare two ways to store the same ordered sequences for interval retrieval and whole-archive sketching. The [raw observations](indexed.json) contain the source, driver, binary, input, archive, sidecar and ordered sketch SHA-256 values. The [table generator](scripts/summarize_indexed.py) uses the Python standard library. Regenerate the CSV from the project root with `python3 benchmarks/scripts/summarize_indexed.py`.

The [cohort extension](COHORTS.md) adds two batch codecs and a second selection algorithm.

## What to compare

Warm sketch ratios use paired times within each run followed by the median within each input. The table gives the median and range across inputs. Dense rows favored decoding in all six trials at the input level. The yeast control uses entropy-coded literals and reconstructs sequence. The current [packed interval measurements](RANGES.md) use a different archive.

| Profile | Inputs | BGZF / GNC [range] | Decoded / direct | GNC / BGZF RSS MiB |
|---|---:|---:|---:|---:|
| Sparse | 6 | 6.50 [5.93, 7.69] | 6.01 | 6.91 / 6.60 |
| Mixed | 6 | 5.36 [4.21, 5.48] | 4.76 | 6.89 / 6.60 |
| Dense | 6 | 0.83 [0.74, 0.91] | 0.82 | 7.73 / 6.41 |
| Yeast | 1 | 0.11 [0.11, 0.11] | Full scan | 136.62 / 7.40 |

## Measurement protocol

1. Build four times per method, alternating order with warm source pages. GNC uses `c -t 1 --max --index` and either `--no-panel` for yeast or `--aligned` for synthetic panels. The embedded seek table is specific to structural archives. [bgzip](https://www.htslib.org/doc/1.22/bgzip.html) uses its default level, `-@ 1 -i`, followed by `samtools faidx`. Include both .gzi and .fai files. Verify deterministic hashes across builds. Check the final round trip of each method against the input.
2. Use 12 trials per input, task and cache state, balanced across method order. Select the same interval for each method in a trial with random seed 3781. Compare complete wrapped FASTA bytes to a slice of the input. All sketch paths compute k = 21 and s = 1,000. A separate [oracle](scripts/decoded_oracle.cpp) reads the input FASTA. Each timed sketch process must match its complete ordered arrays byte for byte.
3. For each method prepare only its temporary archive and index files in /var/tmp. For cold runs use fsync and POSIX_FADV_DONTNEED. For warm runs read the files. Check every page with mincore before timing and abort on a mismatch. The labels refer to Linux guest data pages. Host storage caches, library pages and hardware caches remain uncontrolled.
4. The wait4 harness measures process creation through exit including serialization. Each time and memory pair is [milliseconds, KiB]. For BGZF build steps sum time and take maximum RSS. Within each profile report the median across per-input medians. The trial identifier is either a one-based inclusive region or the word `sketch`. Each raw trial also records cache state and the measurements in execution order.
5. The 19 inputs yield 912 interval outputs and 1,344 sketch outputs. The independent real-data result applies to one assembly in structural mode. The comparison does not validate alignment quality or transfer synthetic panel speedups to natural cohorts.
