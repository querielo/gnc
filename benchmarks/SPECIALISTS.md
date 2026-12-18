# Specialist compression on the same cohorts

[Raw trials](specialists.json) · [Per-setting results](specialists_summary.csv) · [Verified title costs](titles.csv) · [Input definitions](COHORTS.md)

The primary compression and sketch experiments use the same ten FASTA SHA-256 values. Each panel contains 128 records. We measured five source-order panels and then exchanged the first and 65th records in each. The two plant organelles come from the same accessions. The three fly windows come from the same fly lines. These are two studies, and repeated measurements and alternate orders are dependent.

## Results

Each entry counts the entire archive, including the reference, original titles, layout and framing. For each specialist we use the smaller median across its tested settings. Structural is the same GNC build with carrier coding disabled.

| Panel | Structural | GNC native | AGC | MBGC | NAF | JARVIS3 |
|---|---:|---:|---:|---:|---:|---:|
| Plastid | 50,825 | **36,327** | 49,206 | 42,717 | 48,561 | 92,160 |
| Mitochondria | 108,526 | **92,891** | 105,576 | 104,943 | 110,573 | 215,040 |
| Fly 1 | 256,275 | **125,553** | 163,821 | 166,710 | 131,161 | 378,880 |
| Fly 2 | 205,871 | **102,203** | 174,252 | 136,941 | 110,475 | 317,440 |
| Fly 3 | 227,523 | **112,987** | 242,356 | 152,511 | 122,118 | 358,400 |

GNC selected the carrier representation on all ten inputs. Its archives were 4.3–15.0% smaller than the best specialist per input across both orders. MBGC was closest on both plant files and NAF on all fly files. Relative to structural coding alone, GNC saved 14.3–51.0%. All 235 complete-file trials matched the SHA-256 of the entire input. The other 30 trials reproduced the earlier canonical GNC archives. The [sketch audit](scripts/audit_cohorts.py) also checks native hashes against the same ordered oracle results.

Trying both cores costs time. In source order, median GNC encoding took 113–1,826 ms versus 91–489 ms for MBGC mode 3. See the CSV for time and memory by setting. These suites ran concurrently.

## Additional windows

After freezing GNC and the settings, we tested the next three disjoint 154,478-base windows on chromosome 2L at zero-based offsets 4, 5 and 6 million. These use the same lines, sampling, filtering and reference fill. They test new genomic regions within one study. Each configuration ran once in source order. The [15 additional trials](windows.json) all recovered the exact file. GNC saved 6.5-12.1% against the smaller of the two specialists across their tested settings.

| Window | GNC native | MBGC | NAF |
|---|---:|---:|---:|
| Fly 4 | **146,736** | 200,751 | 159,501 |
| Fly 5 | **104,528** | 144,860 | 118,868 |
| Fly 6 | **125,372** | 164,954 | 134,072 |

## What the archive must restore

1. **Ordered sequences.** GNC `c --aligned --max` reproduces the ordered sequence bytes with generated headers. We compare all rows directly and require the archive digest to match the earlier query experiment. The specialist tools also retain original headers in these tests. A small sequence-only advantage can therefore reflect the contract.
2. **Exact file.** GNC `cf --max` preserves layout and compares a structural core with a carrier core on eligible panels. The latter uses structural coding for the first row and groups shared edits across the other rows. No external files are needed. Each specialist output is checked against the full SHA-256 of `in.fa`. The inputs have positional titles and one LF-terminated sequence line per record. These results do not imply that every tool preserves arbitrary FASTA layouts, wrapping or case.
3. **Title cost.** For these inputs alone, the [title check](scripts/verify_titles.py) stores each full header line in a level-9 gzip file and restores the original titles over canonical decoded rows. It verifies all ten complete file digests. The additional 257 bytes are included in the two-file total. This is a sensitivity check for these unwrapped records. It is not a native GNC feature.

The [driver](scripts/benchmark_specialists.py) places each complete archive by itself in a new decode directory. A missing output or a wrong sequence fails the run. The [summary](scripts/summarize_specialists.py) also checks file preservation, trial counts and correspondence to the sketch and title experiments. AGC receives its first record as a separate reference and the remaining 127 records together. Concatenating the two inputs gives the exact source FASTA. The archive includes the reference. All other encoders receive the single source FASTA.

## Experimental settings

| Tool | Bioconda Linux x86-64 build | Settings tested |
|---|---|---|
| [AGC](https://github.com/refresh-bio/agc) | `agc=3.2.5=h9ee0642_0` | `create -c` with defaults and with `-s 150000 -b 128`. Decode with `getcol -l 2000000` to avoid rewrapping. |
| [MBGC](https://github.com/kowallus/mbgc) | `mbgc=2.1.6=hc52dbad_0` | Single-file lossless modes 1 and 3. |
| [NAF](https://github.com/KirillKryukov/naf) | `naf=1.3.0=h7b50bb2_5` | `ennaf` levels 1 and 22, decoded with `unnaf`. |
| [JARVIS3](https://bioconda.github.io/recipes/jarvis3/README.html) | `jarvis3=3.7=h7b50bb2_3` | FASTA wrapper, level 9 on all inputs and 25 on source orders. The full tar file includes title and auxiliary streams and tar padding. |

For GNC, AGC, MBGC and NAF we rotated the eight configurations across three fresh encodes and decodes per input. The table shows the smaller median archive in bytes for each specialist, an explicit best-of-tested comparison. Both settings remain in the CSV. The structural ablation runs once per input. JARVIS3 is a single size check per setting because its wrapper launches several programs. We exclude its timings from the summary. We tested fixed settings with knowledge of the data. This is not a blind ranking or a search for optimal parameters.

The [query study](COHORTS.md) uses the canonical encoder. The compression rerun records binary hashes and full command templates. Timings use [wait4](scripts/measure_process.c) on one Core Ultra 9 275HX under Linux on WSL. Each encode or decode reports wall milliseconds and peak RSS in KiB. We requested one thread where supported. Helpers can run concurrently. Timing includes process launch and file output, excludes input splitting and validation, and does not control disk caches or other host activity. Local validation jobs overlapped part of the run. Size and successful reconstruction are the primary endpoints.
