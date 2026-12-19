# Unaligned assemblies and input order

[All sizes, times and memory](assemblies_summary.csv) · [Trial data, commands and hashes](assemblies.json) · [Penalty selection](PENALTIES.md) · [Plain pack costs](README.md)

## Standalone archive bytes

| Common input | FASTA bytes | GNC cf --max | AGC | MBGC | NAF |
|---|---:|---:|---:|---:|---:|
| Toad mitochondria | 454,940 | **14,661** | 36,066 | 16,110 | 16,668 |
| Col-0 assemblies | 375,538,342 | **30,453,004** | 35,356,582 | 32,563,399 | 66,794,195 |
| Yeast assemblies | 342,512,360 | 41,280,817 | 49,598,994 | **40,406,717** | 61,073,013 |

Each specialist gets the smaller median across two settings. Each decoder started with only its archive in a fresh directory. Every reconstructed FASTA matched its input SHA-256. All references count toward size.

- [Plant](https://zenodo.org/records/21628285) includes three assemblies of Arabidopsis Col-0 in run order, two Flye and one curated hifiasm, with 130 records and 375,537,542 sequence bytes. These are technical replicates.
- [Yeast](https://zenodo.org/records/19046865) includes all 30 purged FASTA assemblies from the collection, ordered by basename then archive path. The 16 HiFi and 14 ONT assemblies share strains. They contain 469 records and 342,509,187 sequence bytes.
- Both assembly inputs keep all sequence bytes, contig order within assemblies and contig lengths. The [driver](scripts/benchmark_large.py) assigns positional titles and one LF-terminated sequence line per record. It performs no alignment, masking, reference fill or filtering. AGC receives one file per assembly. Concatenating those files gives the exact input to the other tools.
- [Toad](https://zenodo.org/records/14044209) uses the [same standardized panel](INDEPENDENT.md#common-fasta-inputs) as before, 27 records of 16,844 bases. Standardization uppercases and replaces non-ACGTN symbols with N. This panel informed the penalty candidates.

On the [27 cyclic rotations](scripts/benchmark_order.py) the GNC archives ranged from 14,661 to 15,399 bytes. MBGC ranged from 16,041 to 16,772 in mode 1 and 16,205 to 17,343 in mode 3. GNC was smaller on every rotation. This tests order within one known cohort. The two GNC builds used the same parser here because the comparison did not request an index.

## Time and memory

The CSV reports median wall milliseconds and peak RSS in KiB. We requested one thread where supported. Times include process startup and file I/O, excluding preparation and verification. The toad comparison used three runs per setting. The assembly comparison used two runs per GNC build and one per specialist setting. Suites overlapped on one WSL host. These observations cannot establish throughput rankings. The [release comparison](README.md) includes three runs per setting for unindexed GNC pack and fixed specialist commands.

## Original file checks

The [native audit](scripts/audit_native.py) packed the unmodified decompressed FASTA files as two multi-file archives, 30,453,169 and 41,281,062 bytes. Yeast filenames include the archive path to disambiguate repeated basenames. GNC recovered all 33 names as supplied and every file byte, including titles and wrapping. These archives are separate from the common-input comparison.

All 20 earlier native inputs round-tripped. The recorded byte deltas refer to the development archives present at audit time. The [current repeat](independent.json) independently reproduces all 20 GNC archive digests.
