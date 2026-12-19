# Changelog

## Unreleased

- Added `pack` and `unpack` for byte-exact FASTA recovery. Structural archives use packed literals and need no stored sketch prefixes.
- Added an optional in-archive index with `pack --index`, blockwise seeks and compact substitution masks. Older archives remain readable.
- Extended exact seeds locally across divergent spans. Both plain and indexed packing can change copy provenance. Repack to obtain the new links. See [accuracy and costs](benchmarks/GAPS.md).
- Added direct lengths, composition, N runs, named BED extraction, FASTA export and region lists. Tightened validation of options, numbers and out-of-range starts.
- Streamed packed spans into sketches and added strand-invariant fingerprints for k above 31. Fixed a read beyond the final literal buffer.
- Updated `cf --max` to compare complete archives under both structural penalties and consider a panel with a compressed first row. Use `--no-panel` for earlier readers and `--penalty 3` or `--penalty 6` for a single structural pass.
- Split C++ implementation files by responsibility while retaining one translation unit. Added persistent C and Python readers, a C example, pkg-config support and optional twoBit interchange.
- Added versioned reports, workflow examples, Conda packaging and external checks for FASTA, FAI, BED, indexed VCF, GFA and Newick.
- Published [benchmark inputs and results](benchmarks/README.md) and a [second-host replication workflow](benchmarks/GAPS.md#replication).

## 1.0.0

- Store ordered sequences, aligned substitution panels and byte-exact FASTA collections.
- Query structural archives through copy provenance and compute exact sketches from aligned panels using a shared reference prefix or virtual scans.
- Provide the command-line program, a C ABI and Python bindings.
- Publish round-trip tests, coordinate checks and reproducible comparisons with indexed FASTA and specialist compressors.
