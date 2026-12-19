# Additional compression studies

[All timings and sizes](independent_summary.csv) · [Paired trials](independent.json) · [Original FASTA trials](layout.json) · [Earlier panels and tool builds](SPECIALISTS.md)

The current build revisits three earlier studies. The two toad inputs come from one study. Toad mitochondria informed the mismatch penalties and count as development data. See the [fixed-penalty comparison](PENALTIES.md) for all settings.

## Common FASTA inputs

| Study and data | Records | Bases per row | Symbols mapped to N | GNC | AGC | MBGC | NAF | Prior/current time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [Medicago plastid matrix](https://zenodo.org/records/7430712) | 86 | 51,883 | 46,104 | **38,655** | 60,918 | 40,536 | 50,713 | 0.98 |
| [Manta ray mitogenomes](https://zenodo.org/records/7312296) | 34 | 18,159–18,174 | 0 | **11,866** | 27,726 | 11,928 | 12,972 | 1.00 |
| [Toad mitogenomes](https://zenodo.org/records/14044209) | 27 | 16,844 | 1,015 | **14,661** | 36,066 | 16,110 | 16,668 | 1.00 |
| [Toad RAD alignment](https://zenodo.org/records/14044209) | 52 | 628,293 | 80,961 | **300,512** | 902,761 | 406,433 | 534,255 | 0.92 |

Sizes count the complete standalone archive in bytes. We preserved row order and lengths, converted lowercase to uppercase, kept ACGTN, mapped all other symbols to N, and wrote positional S0, S1, … headers with one LF-terminated sequence line each. No sites were dropped, realigned or filled from a reference. The [input reader](scripts/benchmark_independent.py) pins each download by SHA-256. It reads the concatenated NEXUS matrix in the plant ZIP and the FASTA records in the other studies. Normalization is lossy relative to the source files and can increase repetitions. The comparison measures exact recovery of the resulting inputs.

The archive and input hashes include headers. AGC used the first record as an internal reference and the remaining records as a second file. We report the smaller median across two settings per competitor, three fresh builds each. The two AGC settings, MBGC modes 1 and 3, and NAF levels 1 and 22 match the [earlier comparison](SPECIALISTS.md#experimental-settings). The six specialist configurations rotated over three rounds. Each decoder received only the archive in an empty directory. All 72 specialist runs and 48 paired GNC runs on these four files restored every input byte.

On manta, the GNC advantage over MBGC was 62 bytes. On toad mitochondria it was 1,449 bytes. The [rotation test](ASSEMBLIES.md) quantifies sensitivity to input order.

## Original FASTA files

We separately checked the three unmodified FASTA downloads, including case, ambiguity symbols, header text, wrapping and line endings. There is no source FASTA for the concatenated plant matrix. Each specialist setting ran once here. The [layout check](scripts/benchmark_layout.py) split AGC at the second header and requested the original sequence width, 60 for the two wrapped files. A dash means neither tested command reproduced the input SHA-256. No decode repair was allowed.

| Original input | Input bytes | GNC | AGC | MBGC | NAF |
|---|---:|---:|---:|---:|---:|
| Manta | 619,244 | **11,906** | 28,711 | 11,982 | 13,024 |
| Toad mitochondrial | 470,357 | 15,136 | — | — | — |
| Toad RAD | 33,761,869 | 638,768 | — | — | — |

GNC restored all three originals. NAF restored both toad files after CRLF-to-LF normalization, and AGC did so for RAD. The raw report includes decoded hashes and this separate newline diagnostic. These outcomes apply only to the tested commands. We make no comparative size claim where only GNC met the byte contract.

## Encoding cost

Each of 20 files received six pairs of one-thread `cf --max` encodes, alternating the first build. Both executables came from portable Release builds. The [previous index](scripts/prior_index.patch) is the comparison. Neither build requested an index here. All 240 archives matched across builds for each input. All extractions matched their input SHA-256. Prior/current is the median paired ratio of encoding times. Differences near one on a shared host do not support a speed claim. See the CSV for quartiles, encode and decode milliseconds and peak RSS in KiB.
