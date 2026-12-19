# Generator Numeration (GNC)

GNC stores FASTA files losslessly. Extract intervals, compute sketches and compare shared coordinates directly in a `.gnc` archive. Use `unpack` to recover the original files.

**Zero-decode queries** read packed symbols, metadata or a panel root without reconstructing the collection. Pass `--zero-decode` to reject a fallback to full reconstruction or structural literal expansion. A scan can still visit every base.

[Pipeline and integration checklist](INTEGRATION.md) · [Query reference](paper/query_definitions.md) · [Benchmarks](benchmarks/README.md) · [Paper](paper/manuscript.pdf) · [Markdown edition](paper/manuscript.md) · [Format](FORMAT.md)

## Build

Download a binary from the [v1.0.0 release](https://github.com/querielo/gnc/releases/tag/v1.0.0) or build from source. Use a C++20 compiler, CMake, zlib and Zstandard development packages. Tests also use Python 3. On Debian or Ubuntu install `build-essential cmake pkg-config zlib1g-dev libzstd-dev python3`.

```sh
git clone https://github.com/querielo/gnc.git
cd gnc
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DGNC_NATIVE_OPT=OFF
cmake --build build -j 2
ctest --test-dir build --output-on-failure
```

On Windows use `-DGNC_FETCH_DEPS=ON` for the dependencies. Add `--config Release` to the build and `-C Release` to CTest. On Linux, `make -j2` builds for the local CPU.

## Try it

Run from the repository root after a Linux or macOS CMake build.

```sh
printf '>one sample\nacgtTAGCGTACGA\n>two\nACGTTAGAGTACNN\n' > sample.fa
./build/gnc pack sample.fa sample.gnc
./build/gnc verify sample.gnc
./build/gnc sizes --zero-decode sample.gnc
./build/gnc sketch --zero-decode sample.gnc -k 5 -s 4
./build/gnc unpack sample.gnc restored
cmp sample.fa restored/sample.fa
```

Pass one or more files with distinct basenames before the archive name. Use an empty destination directory. GNC preserves headers, case, wrapping and line endings. For gzip inputs it preserves the decompressed bytes. Use `--` before positional paths beginning with a dash.

## Direct queries

```sh
./build/gnc composition --zero-decode sample.gnc > composition.tsv
./build/gnc gaps --zero-decode sample.gnc > gaps.bed
./build/gnc faidx --zero-decode sample.gnc one:2-7
./build/gnc faidx --zero-decode sample.gnc --all > normalized.fa
./build/gnc faidx --zero-decode sample.gnc > normalized.fa.fai
printf 'two\t1\t6\n' > ranges.bed
./build/gnc bed --by-name --zero-decode sample.gnc ranges.bed
```

For repeated interval queries on structural collections, add `--index` at pack time. The index lives inside `.gnc` and points to the existing packed bases. Plain `pack` omits this index. Indexed packing can spend more memory to reuse earlier records, so archive size and copy provenance may change. The same query works with both.

```sh
./build/gnc pack --index sample.fa indexed.gnc
./build/gnc verify indexed.gnc
./build/gnc faidx --zero-decode indexed.gnc one:2-7
./build/gnc bed --zero-decode --by-name indexed.gnc ranges.bed
```

Verify the archive after copying or changing it. The interval CLI skips a full CRC scan. For repeated requests in one process, keep a [reader](python/README.md#persistent-reader) open. See [interval benchmarks](benchmarks/GAPS.md#interval-checks) and [report schemas](schemas/README.md).

- **Coordinates.** FASTA regions are one-based and inclusive. Starts beyond the last base fail and ends are clipped. BED intervals are zero-based and half-open. `faidx -r regions.txt` accepts one region per line.
- **Export.** FAI offsets refer to the normalized, 60-column `faidx --all` export. Use `unpack` for the original layout. Verification, append and recovery require reconstruction.
- **Sketches.** GNC stores no sketches. Above k = 31, the packed scan is sequential and 64-bit fingerprints can collide.

## Interpreting comparisons

`pack` compares the complete sizes of a structural archive and an eligible carrier panel. Use `c --aligned` only for records with established substitution coordinates.

Byte-exact recovery does not guarantee correct ancestral coordinates. Structural comparisons depend on the copies selected during packing. Keep the same archive for reproducible comparisons and report callable length with identity. On three held-out public alignments, [coordinate recall](benchmarks/GAPS.md#held-out-public-alignments) ranged from 2.0% to 90.8%. Older archives remain readable. Repack the original inputs to obtain the revised links.

## Other interfaces

- The [Python package](python/README.md) uses the shared library or executable. The [C example](integrations/example.c) uses the [public ABI](include/gnc.h).
- The [Snakemake workflow](integrations/snakemake/Snakefile) packs, verifies and queries a sample. It can also build a normalized FASTA and matching FAI for downstream readers. The [Dockerfile](Dockerfile) builds the standalone command.
- `c` and `d` preserve normalized records in order. `cf` and `df` preserve native FASTA files and allow entropy coding. `cf --max` compares two penalties, which costs extra encoding time. Some direct queries require packed literals.
- Run `gnc --help` for all commands. See [Contributing](CONTRIBUTING.md) for tests and [benchmark reproduction](benchmarks/README.md) for the paper tables.

## Licensing

Kirill Osipov releases the GNC software and its documentation under the [MIT license](LICENSE). The [manuscript](paper/README.md) is © 2026 Kirill Osipov, all rights reserved. Previously granted permissions remain in effect.

[Citation](CITATION.cff) · [Archived v1.0.0](https://doi.org/10.5281/zenodo.25428702) · [Security](SECURITY.md)
