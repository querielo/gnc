# Contributing to GNC

Build from a clean checkout and run `make test` and `make test-range` on Linux. For a portable build, follow the CMake instructions in the [README](README.md). Run `make test-san` when changing the parser or decoder.

Keep the two lossless contracts separate. Test `c` and `d` against ordered normalized records. Test `cf` and `df` against complete decompressed file bytes. Document format changes in [FORMAT.md](FORMAT.md) and add a regression for each bug fix.

Compare new queries with an independent implementation on the original input. For benchmark claims, preserve input digests, exact settings, tool builds, full output checks, timing samples and peak memory. Keep generated binaries and downloaded datasets out of the repository.

## Source layout

The CLI and shared library compile the same translation unit. `src/gnc.cpp` owns the common types, byte I/O and C entry points. Its private includes group the implementation by responsibility.

- `fasta`, `matches`, `parse`, `entropy`, `structural` and `panel` implement the codecs.
- `container` and `native` preserve metadata and original layout.
- `anchor_projection` and `rows` resolve copies and edits. The query modules consume these views.
- `cli` declares valid arguments and dispatches commands. Keep help, completion, bindings and tests consistent.

Follow `.clang-format`. Explain format invariants and exceptions where the code alone is ambiguous. Run `tests/test_integration.py --bin ./gnc --lib ./libgnc.so --external` through Python to compare exports with samtools, bedtools, SeqKit, bgzip and tabix.

## Rebuild the paper

Regenerate the [benchmark tables](benchmarks/README.md) before editing the paper. The [LaTeX source](paper/manuscript.tex) is authoritative. With TeX Live, BibTeX, Pandoc (tested with 3.15), Python 3.11+ and PyYAML installed, run the following from the repository root.

```sh
cd paper
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
python3 -B sync_markdown.py
```

The Markdown generator reads the final LaTeX labels. Review the rendered pages and commit both reading editions alongside the source.
