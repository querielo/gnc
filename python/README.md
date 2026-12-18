# pygnc

Python bindings for the [GNC archive library](https://github.com/querielo/gnc). From the project root, build GNC and run `python -m pip install ./python`. Point the wrapper at the shared library or install the `gnc` executable on PATH.

```python
import pygnc

archive = pygnc.open("sample.gnc", lib_path="./build/libgnc.so")
print(archive.qc())
```

The example uses a Linux CMake build. On macOS use the corresponding dylib and on Windows use `build/Release/gnc.dll`. The library and executable should match the Python package version.

## Native files and direct queries

```python
import pygnc

packed = pygnc.pack("sample.fa", "sample.gnc", bin_path="./build/gnc")
direct = pygnc.open("sample.gnc", bin_path="./build/gnc", zero_decode=True)
print(direct.sizes())
print(direct.gaps())
direct.export_fasta("normalized.fa")
packed.unpack("restored")
```

A strict handle rejects operations that require reconstruction. Use the ordinary handle for verification and native recovery. The [query reference](../paper/query_definitions.md) describes the output contracts.

## File interchange

Pass one region to `direct.faidx("chr1:1-20")` or pass a list for a batch. Regions use one-based inclusive coordinates. The zero-based `slice` method takes both bounds or neither.

For a validated panel, `panel.vcf()` returns text. `panel.vcf(bgzf=True)` returns bytes via a temporary file because the C capture interface handles text. For large exports use `panel.vcf(bgzf=True, out="panel.vcf.gz")` to write the file directly and receive metadata. See the [integration checklist](../INTEGRATION.md) for indexing and tests.

## Persistent reader

```python
with pygnc.Reader("sample.gnc", lib_path="./build/libgnc.so") as reader:
    print(reader.fetch("one", 1, 7))
```

Open once per worker. Opening checks the archive CRC where available. Archives made with `pygnc.pack(..., index=True)` use the embedded interval index. On Linux and macOS the reader maps the file for its lifetime. Keep the file stable until you close the handle. Fetch uses an exact ID from `gnc sizes` and zero-based half-open coordinates with no clipping. Only packed structural archives and carrier panels support this interface. The reader always requires the shared library. Do not copy the handle or close it while in use. The [C header](../include/gnc.h) exposes the same lifetime through `gnc_reader_open`, `gnc_reader_fetch`, `gnc_free_string` and `gnc_reader_close`.
