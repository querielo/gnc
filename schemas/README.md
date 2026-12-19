# Report contracts v1

The [v1 directory](v1) contains JSON Schema 2020-12 contracts for successful `verify`, `qc`, `stats`, `sketch` and `compare` reports on stdout without `--out`. Select the schema by command. The archive's `format_version` describes its file format. Applications should pin the GNC major version separately.

During 1.x, required keys, types, units, coordinate conventions and the following tab-separated columns remain stable. Readers must accept extra JSON fields and ignore object order. Only the common statistics fields are stable across structural archives and panels. Timings are milliseconds. Null comparison estimates mean no defined comparison. Read sketch hashes as unsigned 64-bit integers without rounding. A hash or canonicalization change requires a separately identified sketch contract.

| Command | Header | Columns |
|---|---|---|
| `sizes` | none | record ID, length in bases |
| `gaps` | none | record ID, inclusive start, exclusive end of an N run |
| `composition` | yes | name, length, A, C, G, T, N, other, GC_fraction |
| `qc --out` | yes | file, contigs, total_bp, N50, L50, N90, L90, auN, min_len, max_len |

Use the exact identifiers from `sizes`. BED and reader calls use zero-based half-open coordinates. CLI FASTA regions use one-based inclusive coordinates. The reader rejects out-of-range ends. FASTA regions clip them. GC uses A+C+G+T as denominator. Standard exports retain their own specifications. Treat other command summaries as experimental.

The public C ABI in `include/gnc.h` stays backward compatible within major version 1. Readers must finish using a handle before closing it. Free strings with the same library that returned them. No forward compatibility with newer archive features is implied. Keep the encoder version, input hash and a verified recovery path.

Run `python tests/test_schemas.py build/gnc` with `jsonschema` installed. The fixtures cover native FASTA and aligned panels.
