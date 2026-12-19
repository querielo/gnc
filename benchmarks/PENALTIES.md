# Selecting the mismatch penalty

[Per-setting sizes, times and memory](penalties_summary.csv) · [Raw trials, commands and SHA-256 hashes](penalties.json) · [Earlier assembly comparison](ASSEMBLIES.md)

## Rule and evaluation

Every `cf --max` input gets two structural encodings, penalty 6 first and 3 second. A lower penalty lets a copy span more mismatches. We also try the existing carrier encoding when eligible. Each candidate must beat the current complete archive size, including a seek table if requested. No input-size, organism or N-content test chooses the penalty. `--penalty 6` and `--penalty 3` fix just the structural penalty. Default `cf` still uses 6 in one pass.

Toad mitochondria informed the choice of 3. The four studies below were held out for the original comparison. This rerun reuses them. Every setting and input is included.

## Four studies

Complete archive bytes on common files. We report the median of three trials per setting, then choose the smaller median per specialist. Bold marks the smallest of the four compressors.

| Study | Records | Sequence bytes | Mapped to N | Fixed 6 | Fixed 3 | GNC auto | MBGC | AGC | NAF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [Antarctic fish](https://zenodo.org/records/10359946) | 5 | 104,731 | 0 | 11,592 | 10,622 | **10,622** | 13,415 | 18,651 | 15,714 |
| [Rock iguanas](https://zenodo.org/records/6462086) | 21 | 238,392 | 1,581 | 19,943 | 17,876 | 17,876 | **16,811** | 55,849 | 17,678 |
| [Vipers](https://zenodo.org/records/10866351) | 73 | 36,478,538 | 39,493 | 359,506 | 359,506 | **359,506** | 446,780 | 862,991 | 404,760 |
| [Grasses](https://zenodo.org/records/13778480) | 910 | 62,477,870 | 14,926,230 | 691,242 | 688,178 | 688,178 | 833,289 | 1,408,404 | **595,093** |

The [driver](scripts/benchmark_holdout.py) reads all five fish mitochondrial assemblies in filename order, the iguana mitochondrial coding alignment, the 73-record viper matrix and the final reduced grass plastome alignment. It preserves within-file order and lengths, uppercases, maps non-ACGTN symbols including gaps to N and emits positional headers and one LF-terminated sequence line per record. These changes discard information, particularly on grasses. Every one of the 108 standardized trials recovered the input SHA-256 from the archive alone.

The [pinned builds](SPECIALISTS.md#experimental-settings) use MBGC modes 1 and 3, NAF levels 1 and 22, and AGC defaults and `-s 150000 -b 128`. AGC stores the first record as an internal reference and the remaining records as a second file with `-c`. Extraction uses `getcol -l 100000000`. We requested one thread where supported.

### What changes the result

- Fixed 3 matched the automatic archive hash on all four common inputs. Relative to fixed 6 it saved 8.4% on fish, 10.4% on iguanas and 0.4% on grasses. The viper archives tied.
- With carrier coding disabled, [structural-only runs](scripts/benchmark_structural.py) gave 796,760 and 796,973 bytes on vipers at penalties 6 and 3. Carrier coding accounts for the much smaller 359,506-byte result. Disabling it left the other three size pairs unchanged.
- Automatic selection took 1.72–3.26 times as long as fixed 3 and 1.76–3.01 times as long as fixed 6 by median encode time on the four common inputs. Some jobs overlapped on a single WSL host. These observations include startup and I/O and exclude preparation and checking. They do not predict isolated throughput.

## Original bytes

We also used each unmodified FASTA, concatenating the five LF-terminated fish files verbatim for a single-file comparison. Each setting ran once. AGC requested the source line width. A dash means neither tested command recovered the input SHA-256. We exclude those sizes from the comparison. The [layout trials](scripts/benchmark_originals.py) retain decoded hashes and a separate newline diagnostic.

| Input | File bytes | Fixed 6 | Fixed 3 | GNC auto | MBGC | AGC | NAF |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fish | 106,121 | 11,649 | 10,679 | **10,679** | 13,472 | 18,742 | 15,765 |
| Iguana | 245,023 | 20,667 | 18,609 | 18,609 | — | — | — |
| Viper | 37,208,674 | 819,291 | 819,428 | 819,291 | 462,200 | 905,317 | **423,246** |
| Grass | 63,289,020 | 708,609 | 705,419 | **705,419** | 850,226 | — | — |

The original viper file favors penalty 6 by 137 bytes. NAF wins on that file. Only GNC passed the original iguana comparison. NAF matched it after newline normalization. The original grass file contains question marks. Only GNC and MBGC restored it exactly under these commands. GNC also recovered the eight individual source files byte for byte.

## Earlier inputs

| Common input | Fixed 6 | Fixed 3 | GNC auto | MBGC | AGC | NAF |
|---|---:|---:|---:|---:|---:|---:|
| Medicago | 39,117 | 38,655 | 38,655 | 40,536 | 60,918 | 50,713 |
| Manta | 11,866 | 11,930 | 11,866 | 11,928 | 27,726 | 12,972 |
| Toad mitochondria | 17,539 | 14,661 | 14,661 | 16,110 | 36,066 | 16,668 |
| Toad RAD | 300,512 | 300,512 | 300,512 | 406,433 | 902,761 | 534,255 |
| Plant assemblies | 30,627,492 | 30,453,004 | 30,453,004 | 32,563,399 | 35,356,582 | 66,794,195 |
| Yeast assemblies | 41,814,842 | 41,280,817 | 41,280,817 | 40,406,717 | 49,598,994 | 61,073,013 |

The [four earlier panels](INDEPENDENT.md) received three GNC trials per setting. The two [unaligned collections](ASSEMBLIES.md) received one per setting. Fixed 6 saves 64 bytes on manta. The [native audit](scripts/audit_native.py) checks all 20 earlier inputs and the two multi-file archives containing all 33 original assemblies. The audit records changes against the archived development measurements.
