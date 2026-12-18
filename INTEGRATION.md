# GNC integration and release checklist

**Recommendation — run a public technical preview after platform testing.** Lead with lossless FASTA archiving and direct queries. The most useful first audience is a group keeping versioned FASTA collections and repeatedly exporting QC reports or sketches.

## Suggested pipeline

```text
sample.fa.gz → pack → sample.gnc → verify → sample.verified.json
                                     │
                       ┌─────────────┼─────────────────┐
                     reports       sketch       optional exports
                sizes, GC, gaps    JSON         BED intervals or FASTA + FAI
```

With `gnc` and Snakemake on PATH, run the [workflow](integrations/snakemake/Snakefile) from the repository root. Start in a clean work directory for each dataset version. This example creates synthetic input and writes results under `build/demo`.

```sh
mkdir -p build/demo
printf '>one example\nacgtTAGCGTACGA\n>two\nACGTTAGAGTACNN\n' | gzip -c > build/demo/sample.fa.gz
printf 'two\t1\t6\n' > build/demo/sample.bed
snakemake -s integrations/snakemake/Snakefile --cores 8 \
  build/demo/sample.sizes build/demo/sample.sketch.json \
  build/demo/sample.intervals.fa build/demo/sample.normalized.fa.fai
samtools faidx build/demo/sample.normalized.fa two:2-6
```

Expect `CGTTA`. The sizes target also creates composition, gap and QC reports. Omit the interval target when no BED file is available. Omit the normalized FASTA target to avoid writing a full sequence export. For plain FASTA, supply `sample.fa` and append `--config suffix=.fa`.

1. **Ingest once.** Keep original filenames unique. Record the input checksums, version and command. Check that the input really is FASTA. Verify the archive and compare unpacked bytes against the decompressed inputs before retiring any source copy.
2. **Query repeatedly.** Use `--zero-decode` for direct reports, sketches and named intervals. Store the archive checksum next to derived reports. Verification reconstructs records. A direct scan may visit every symbol, and a complete export writes every normalized base.
3. **Choose the handoff.** Keep GNC for whole-collection scans. For repeated warm batches, pack with `--index` or keep a persistent reader open. For occasional cold requests, compare with indexed FASTA or BGZF on your storage. Export FASTA with its FAI for other tools. For original case, descriptions and line wrapping, use `unpack`. Regenerate the FAI if the FASTA bytes change.
4. **Preserve provenance.** Save `gnc list` and `gnc sizes` in archive order. Check for duplicate or remapped identifiers. Match BED chromosome names to `sizes`. Keep metadata in a separate sample sheet. Never infer alignment from equal lengths.

For a **previously validated substitution alignment**, use a separate `gnc c --aligned` archive for positional queries. This branch assigns canonical labels such as `S0`. Keep a mapping back to the original input order. For an eligible direct panel, the following commands export and index a haploid VCF.

```sh
gnc c --aligned panel.fa panel.gnc
gnc vcf --zero-decode panel.gnc --chrom REF0 --bgzf --out panel.vcf.gz
tabix -p vcf panel.vcf.gz
```

The VCF reference is the first row. Confirm the coordinate system and sample mapping before downstream use. A failed direct query should fail the pipeline. Avoid automatic fallback or alignment overrides.

## Repeated interval queries

Add `--index` at pack time for fast CLI queries. The archive retains one packed literal stream. The optional interval index adds span and exception metadata. Windows and standard input currently use a buffered reader. Keep the file unchanged while a reader is open. The persistent reader checks the container CRC on open. The `faidx`, `bed` and `slice` CLI paths skip that full scan, so verify after each transfer.

```sh
gnc pack --index sample.fa.gz indexed.gnc
gnc verify indexed.gnc
gnc faidx --zero-decode indexed.gnc two:2-6
gnc bed --zero-decode --by-name indexed.gnc sample.bed
```

See the [reader example](python/README.md#persistent-reader) and [random-access measurements](benchmarks/GAPS.md#interval-checks). The optional [UCSC twoBit](https://genome.ucsc.edu/FAQ/FAQformat) export remains available for interchange.

## Nextflow

With GNC on PATH, run the [DSL2 workflow](integrations/nextflow/main.nf) with one FASTA and a fresh output directory.

```sh
nextflow run integrations/nextflow/main.nf --fasta build/demo/sample.fa.gz --outdir build/demo/results
```

The archive and verification run in one task. Only a successful result feeds the sizes, QC and sketch task. See the [v1 report contracts](schemas/README.md).

## Coverage audit

The CLI declares **41 commands** excluding aliases. The [operation table](paper/query_definitions.md#zero-decode-contract) specifies which archive forms support strict access. This checklist covers FASTA collections and adjacent file formats. No single checklist certifies compatibility with every genomics workflow.

| Area | Available | Boundary or missing operation |
|---|---|---|
| Archive | `pack`, `unpack`, `c`, `d`, `cf`, `df`, `verify`, `append` | Native files preserve decompressed FASTA bytes. Append rebuilds normalized records and loses original file layout. Keep a versioned master. No FASTQ quality archive. |
| Inventory and QC | `list`, `sizes`, `composition`, `gaps`, `qc`, `stats` | GC denominator excludes non-ACGT symbols. Gap reports cover N runs. Assembly statistics do not establish completeness or contamination status. |
| Retrieval | `faidx`, `slice`, `bed`, `subset`, `twobit` | One-based inclusive regions, zero-based half-open BED. Use `bed --by-name` for named intervals. No BED12 block concatenation. Subsets preserve normalized records. |
| Search and comparison | `search`, `qbench`, `pcr`, `sketch`, `compare` | Exact and bounded mismatch search. GNC sketch JSON has its own hash conventions. No Mash or sourmash file interchange claim. |
| Coordinates and exports | `coverage`, `pangenome`, `window`, `regions`, `consensus`, `vcf`, `paf`, `gfa` | Rooted coordinates depend on the parse. GNC coverage measures shared coordinates. Read depth, read mapping and variant calling require separate tools. |
| Panel analytics | `dist`, `ani`, `tree`, `cluster`, `sfs`, `fst`, `ld`, `markers`, `gwas` | Check callable coverage, alignment, sampling and missingness. GNC identity is conditional on the compared sites. Avoid claims of equivalence to external ANI estimators. |

### Integration evidence

| Interface | What passed on Linux | What remains |
|---|---|---|
| samtools and pysam | Generated FAI, ordered region requests and reads spanning FASTA wrapping | FAI addresses the normalized export only. Ranges starting beyond the record now fail. Oversized ends are clipped. |
| bedtools and SeqKit | Stranded BED6 extraction and identifier/length output on synthetic fixtures | Use [bedtools](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html) for BED12 blocks and [SeqKit](https://bioinf.shenwei.me/seqkit/usage/) for sorting, deduplication, sampling and splitting. |
| VCF | bgzip integrity, tabix indexing, indexed retrieval and pysam genotype checks on a synthetic single-site panel | Broader structural variants, multi-allelic cases and independent bcftools validation remain release tests. See [tabix requirements](https://www.htslib.org/doc/tabix.html). |
| Biopython and Gfapy | FASTA sequence equality, Newick leaf names and [GFA 1](https://gfa-spec.github.io/GFA-spec/GFA1.html) path names on a synthetic alignment | A parser accepting a file does not establish biological correctness. PAF has internal field tests only. |
| C and Python | Compiled C example, Python executable and shared-library backends | C captures NUL-terminated text and redirects process streams while running. Use files for binary output and separate processes for concurrent jobs. The persistent C and Python readers access packed archives and panels without CLI capture. |
| Workflow engines | Nextflow 26.10.8 and five [Snakemake](https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html) rules on gzipped input, including a downstream samtools fetch | WDL, CWL and Galaxy adapters remain untested. Other tools consume exports. No native HTSlib plugin. |

The local run used samtools 1.22.1, bedtools 2.31.1, SeqKit 2.10.1, Biopython 1.89, pysam 0.24.1 and Gfapy 1.2.3. All 14 CTest cases passed on Linux under WSL2 and on Windows with MSVC. Linux exercised symlink rejection. Windows lacked symlink privileges and exercised directory rejection instead. The external format fixtures were synthetic. The local Debian Docker image passed verification, twoBit lookup and byte recovery. A bundled CPython 3.12 Linux wheel passed a pack and reader smoke test in a clean virtual environment. macOS still requires a CI run.

### Recheck locally

After the [CMake build](README.md#build), use a Linux environment with samtools, bedtools, SeqKit, bgzip, tabix and the optional Python readers. The tests use temporary synthetic inputs. These packages are unnecessary for ordinary GNC use.

```sh
ctest --test-dir build --output-on-failure
python3 -B tests/test_integration.py --external --bin ./build/gnc --lib ./build/libgnc.so
python3 -m pip install biopython gfapy pysam
python3 -B tests/test_formats.py --bin ./build/gnc
```

## Promotion plan

**Suggested project description**

> Store FASTA collections losslessly, run QC and sketches directly on the archive, and export standard files for existing tools.

1. Confirm version, release date, support contact and package ownership. Require passing CI on all platforms. Run `bash tests/container.sh gnc:1.0.0` for the local container test.
2. Build the [local Conda recipe](packaging/bioconda/meta.yaml) with `conda build --override-channels -c conda-forge -c bioconda --no-anaconda-upload packaging/bioconda`. The Linux package passed installation and query tests.
3. A matching semantic version tag stages a draft GitHub release after platform builds, checksum validation and a container test. Set the repository variable `GNC_PUBLISH_IMAGE=true` only when ready to push the versioned GHCR image. Record the resulting digest. The wheel job uploads CI artifacts only.
4. Once the source tag is public, download its exact archive from [GitHub tags](https://github.com/querielo/gnc/tags). Run `python packaging/bioconda/render.py querielo/gnc v1.0.0.tar.gz recipes/gnc` in a checkout with the output directed to a fresh Bioconda recipe directory. Rebuild the generated recipe against the public URL and follow the [submission guide](https://bioconda.github.io/contributor/index.html).
5. Ask a pilot group to reproduce the pipeline on its own files. Publish failures as well as successful runs. Lead with lossless recovery and direct queries. Include setup costs and the [benchmark limitations](benchmarks/ACCESS.md) with timing claims.
