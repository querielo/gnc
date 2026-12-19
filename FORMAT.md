# GNC Binary Archive Format Specification (v1.0)

This document specifies the on-disk `.gnc` binary archive format and its backward/forward compatibility contract.

## 1. Conventions
- **Byte Order**: Multi-byte fixed-width integers (such as the 32-bit CRC trailer) are **little-endian**.
- **Varints (`vint`)**: Canonical unsigned LEB128 (7 bits per byte, MSB continuation bit). Decoders MUST reject non-canonical 10th bytes (`> 0x01`) and truncated varints.
- **Determinism**: Encoding identical input FASTA sequences with identical CLI flags produces bit-for-bit identical `.gnc` output.
- **Atomic Writes**: All archive writers (`c`, `cf`, `append`, `subset`) write to a sibling temporary file, flush, verify I/O status, and atomically replace the destination via rename.

---

### Native interval index

Native `pack --index` uses optional tag `0x04` or `0x05` for packed structural cores. The reader also accepts both earlier interval formats. Only one interval directory may occur. The normal core retains all sequence and layout information, including uncompressed gap-coded literal exceptions. The container CRC covers the extension. Older readers skip unknown tags and can reconstruct the FASTA.

#### Packed mask extension (tag `0x05`)

Version 4 uses the version 3 directory. The first two bytes of a block can be `00 03` (forward) or `00 07` (reverse complement). These descriptors use the previously invalid stride code 3. Read the absolute first source position as an unsigned varint. The remaining bytes contain four two-bit XOR masks each, earliest in the low bits. The block length comes from its directory bounds. For length L the reader requires exactly ceil(L / 4) bytes. Unused high bits are written as zero. The source moves one position per output base in the specified direction. The reader applies the XOR and then the strand transform.

All other blocks use the predicted format below. The writer packs only continuous runs on one strand when the complete replacement is smaller. Archives without such blocks retain version 3. These masks encode transformations. They require the original source bases to yield sequence.

#### Predicted block index (tag `0x04`)

Version 3 uses the block layout below with directory words of 1, 2, 4 or 8 bytes. The writer picks the smallest width covering all block ends and offsets. All other tables retain their 64-bit fields. A period-one repetition can point at its original symbol with zero stride.

Two predicted source positions start at zero in each block. Call them A and B. Read one unsigned varint per span.

| Code | Length and transform | Initial source |
|---|---|---|
| 0 | Read a version 2 descriptor with its two varints | A plus the signed delta |
| 1–3 | One forward base with the code as XOR mask | A |
| ≥4 | Length `code >> 2`, forward, unchanged | Bit 0 selects A (0) or B (1). If bit 1 is set, add the next zigzag varint. |

For code 0 or a code ≥4 with either low bit set, assign B the old A. Always set A to the initial source plus stride times length, modulo 2⁶⁴. This preserves a second prediction across insertions. All ordinary bounds checks still apply to resolved sources.

#### Block index (tag `0x03`)

The value begins with bytes 2 and 8. The record, tandem and exception checkpoint counts and tables follow the fixed-width layout below, with block indices and total block count replacing span indices and span count. The tandem and checkpoint semantics are unchanged. Each record starts a new block, with up to 64 spans per block. Empty records have no blocks.

Each 16-byte directory entry stores two little-endian 64-bit words, the exclusive end in the record and the block offset relative to the byte after the last directory entry. The next offset or the end of the extension bounds the block. Each span uses two varints.

1. `((length - 1) << 5) | flags` uses the five transform bits described below.
2. The zigzag-encoded signed difference between the current source offset and the previous span's initial source offset starts from zero in every block.

Span lengths accumulate from the previous block end within the record, or zero. The final length must end at the directory boundary. A reader binary-searches the directory, then scans the intersecting blocks in order. Decoding the span metadata leaves literal pairs packed.

#### Fixed-width index (tag `0x02`)

The value begins with version byte 1 and word width `w` (4 or 8), followed by varint counts for records, tandems and exception checkpoints. The following tables use unsigned little-endian words. Fields use eight bytes unless marked `w`.

| Table | Fields in order |
|---|---|
| Record directory | Record length, first span index |
| Span count | Total number of spans |
| Tandems | Virtual source start, motif start in record, motif period, record index |
| Exception checkpoints | Running literal position before the next gap, byte offset into the exception stream |
| Spans | Exclusive record end (`w`), source and transform (`w`) |

The first span begins at zero, and each later span begins at the preceding end within its record. The source and transform word stores the initial literal or virtual offset above bit 4. The bottom two bits encode stride plus one. Bit 2 marks reverse strand and bits 3–4 store the substitution XOR mask. Each checkpoint starts a group of 32 exceptions. The stored position is zero for the first group and one past the preceding exception thereafter. Readers resolve tandem sources through their earlier motifs. They can binary-search span ends and checkpoint positions and read only the required literal pages.


## 2. Canonical Self-Describing Container (`v1.0+`)

Every archive written by `GNC` v1.0.0 uses the self-describing container envelope (`tag = 0x10`):

| Offset | Field | Type | Description |
|---|---|---|---|
| `0..3` | `magic` | `4 bytes` | ASCII `'G'`, `'N'`, `'C'`, `0x00` (`47 4E 43 00`) |
| `4` | `container_tag` | `uint8` | `0x10` = self-describing versioned container (`0x01`/`0x02`/`0x03` = legacy unversioned payload) |
| `5` | `format_major` | `uint8` | Major format version (`1`). Incompatible breaking changes increment `format_major`. |
| `6` | `format_minor` | `uint8` | Minor format version (`0`). Additive backward/forward-compatible features increment `format_minor`. |
| `7..` | `incompat_flags` | `vint` | Bitmask of **required** decoding features (bit 0 for a native carrier core, otherwise zero). Unknown bits MUST be rejected with exit code `3`. |
| `..` | `compat_flags` | `vint` | Bitmask of **optional** features. Bit `0` (`0x01`): 4-byte IEEE 802.3 CRC32 trailer present at EOF. Bit 1 records the user alignment assertion for canonical Mode 2. |
| `..` | `ext_bytes_len` | `vint` | Total byte length of the optional TLV extension section (zero if absent). |
| `..` | `ext_tlv` | `bytes[ext_bytes_len]` | Sequence of zero or more TLV records: `(tag: vint, len: vint, value: bytes[len])`. Tag `0x01` (`TLV_SEEK_TABLE`) stores a Zstd-compressed per-record seek table for direct `gnc faidx` access. |
| `..` | `payload_len` | `vint` | Exact byte length of the inner Mode 1, Mode 2, or Mode 3 payload. |
| `..` | `payload` | `bytes[payload_len]` | Inner payload beginning with `'G','N','C',0x00, mode` (`mode ∈ {1, 2, 3}`). |
| `EOF-4` | `crc32` | `uint32 LE` | Present iff `(compat_flags & 1) != 0`. Standard IEEE 802.3 CRC32 over bytes `[0 .. EOF-4)`. |

### Exact Framing & Trailing-Byte Policy
Decoders MUST enforce `payload_end + (has_crc32 ? 4 : 0) == file_size`. Unexpected trailing bytes beyond the container trailer MUST be rejected as corrupt (`exit code 2`).

---

## 3. Backward & Forward Compatibility Contract

1. **Backward Compatibility (Old Archives -> New Readers)**:
   - All `GNC` v1.x readers decode both canonical `0x10` containers and legacy unversioned raw Mode 1/2/3 archives (`magic + mode ∈ {1, 2, 3}`, with or without a trailing CRC32).
2. **Forward Compatibility (New Optional Features -> Older Readers)**:
   - Future minor releases (v1.1, v1.2, …) may attach optional indices, provenance, or sample metadata inside `ext_tlv` (with `incompat_flags == 0`) and set advisory bits in `compat_flags`.
   - `GNC` v1.0 validates TLV framing and cleanly skips unknown optional tags without failing decompression or analytics.
3. **Graceful Upgrade Diagnostics (Future Breaking Features -> Older Readers)**:
   - Any future format change that older readers cannot safely ignore MUST either increment `format_major` (`> 1`) or set a bit in `incompat_flags`.
   - Older readers detect this immediately at the header and exit with **exit code `3`** and a clear upgrade message naming the required version or feature bitmask.

---

## 4. Inner Payload Modes

| Mode | Name | Decoupled Streams |
|---|---|---|
| `1` | **Synteny-DAG** | Record-Arena opcodes, lengths, offsets, SNP counts, SNP gaps (wobble RC / Zstd), transition-first complement-invariant SNP alleles (RC / Zstd), literal exceptions, tandem periods, optional XOR soft-masking RLE, and isolated BMA / Order-6 literal stream (`lit_codec_id` `0..3` single-stream, `4..5` multi-core chunked parallel BMA/O6 for `-t N` & `--index`) |
| `2` | **Aligned Carrier-Group Panel** | 2-bit packed root reference + exceptions, sorted carrier bitmasks, per-group counts, gap-coded positions, transition-first allele RC, and ordered non-ACGT exceptions |
| `3` | **Full-FASTA Multi-File** | Compressed file/header/line-run metadata (preserving filenames, raw headers, CRLF/LF, blank lines, IUPAC, and soft-masking) wrapping a Mode 1 core or a native carrier core |

---

## 5. Standard CLI Exit Codes

| Exit Code | Meaning |
|---|---|
| `0` | Success |
| `1` | General CLI usage, I/O, or parameter error |
| `2` | Archive integrity / CRC32 / corruption / truncation error (`CorruptError`) |
| `3` | Unsupported future archive major version or required `incompat_flags` (`FormatError`) |


## Mode 2 stream validation

Full reconstruction and direct queries share a reader. Each group has a nonempty mask with zero padding bits and a positive item count. Group counts must sum to the declared item total. Mask, count, position-gap and item-exception streams must end exactly after the declared entries. The decoder applies exceptions in ascending item order. The decoded-size limit applies when materializing all rows.

## Direct structural access

`pack` uses existing literal codec 3 in a structural core. Four ACGT codes occupy a byte, starting with the low two bits. Gap-coded exceptions supply the other symbols. The reader indexes exceptions by 64-position blocks and resolves copies, orientation, edits and tandem motifs without allocating a byte per literal. Only metadata and requested output need expansion. A direct structural subset uses this same format with literal runs and no copy dependencies. It preserves normalized records, order and duplicates, dropping native layout.

No sketch extension is written or required. Older optional tag `0x534b` is ignored, including during content verification. The container CRC still covers it. Ordinary queries on entropy-coded legacy files can expand literals. The strict guard rejects this fallback.

For k from 1 to 31, canonical keys are the smaller of the two strand encodings in base 4. For longer windows both encodings are polynomial fingerprints using radix `0x9e3779b97f4a7c15` modulo 2^64. Their minimum is passed to the same SplitMix64 permutation. Long windows can collide before mixing. A non-ACGT symbol invalidates every window containing it. Any positive sketch size is allowed within available memory.

## Mode-2 direct sketch queries

For k above 31 the panel uses a virtual scan. For shorter windows it can also share root work. Decode only the root and group stream, build canonical valid-k-mer root multiplicities, and for each sample update affected root windows using its sorted carrier patches. Remove old occurrences and add new occurrences; select only positive multiplicities in unsigned hash order. No sample sequence array is reconstructed. The unchanged splitmix64 hash, valid ACGT rule, and bottom-s selection retain numerical compatibility with previous sketch results. JSON route metadata is additive; mixed-mode comparisons report false if either side needs sequence decoding.

### Encoder selection

Native FASTA compression uses structural mismatch penalty 6 by default. On every input, `cf --max` evaluates penalties 6 and 3 in that order. Each candidate is a complete archive, including metadata, length fields, optional seek table and CRC. Only a strictly shorter archive replaces the incumbent. The eligible carrier candidate is evaluated last. Neither record count, input length nor the fraction of N symbols determines the structural penalties.

Use `cf --max --penalty 6` or `cf --max --penalty 3` to fix the structural penalty. Both retain carrier eligibility. Add `--no-panel` to measure only structural coding. The decoder reads the selected operations directly, so the penalty needs no feature bit.

### Native carrier core

Mode 3 retains its metadata and length framing. Required bit 0 selects embedded tag `0x82` in place of tag `1`. The tag and flag must agree. A reader without this feature rejects the container with exit 3. The alignment assertion must be clear. Automatic panel selection establishes no alignment guarantee.

The core begins with `GNC\0`, tag `0x82`, then the four Mode 2 counts and seven streams with the usual descriptors. Stream 0 inflates to one raw Mode 1 payload including its magic and tag. It must decode to one record of the declared width without a case stream. Stream 1 is empty because the root already contains its exceptions. Streams 2 through 6 use the Mode 2 group representation unchanged. Decode the root once, apply the patches, then replay the native metadata. There is no recursive panel nesting or external reference.

The writer tries this core under `pack` or under `cf --max` without `--index` or `--no-panel`. It is eligible for 2 to 1,024 equal nonempty uppercase ACGTN records of at most 2^32 - 1 symbols each and at most 2^34 symbols in total. The usual shift screen and 20% sampled variable-column threshold also apply. The structural core wins ties.

### Mode 3 validation and content verification

Native metadata is unchanged on disk. Readers require distinct nonempty output basenames (with no slash, backslash, NUL, dot or dot-dot pathname), valid header/newline runs with positive run counts, no trailing metadata or wrapper bytes, and exact agreement of layout lengths with decoded records. The encoder rejects basename collisions after removing the existing .gz/.bgz suffix. Native file contents are verified separately from canonical sequences via SHA-256 over this framing: 8-byte little-endian file count; for each file, 8-byte little-endian basename byte length, basename bytes, 8-byte little-endian content byte length, exact reconstructed bytes. This hash is calculated from validated contents; it is not an authenticated or stored reference digest.
