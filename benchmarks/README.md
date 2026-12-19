# Benchmark results and reproduction

Start with the [hosted replication](hosted/README.md), [gap recovery and costs](GAPS.md), [matched intervals](gap_ranges.csv) and [whole assemblies](gap_whole.csv). The [manual replication workflow](../.github/workflows/replication.yml) rebuilds the prior, parser-only and complete versions. The [earlier seed study](PROVENANCE.md) and [unindexed sketches](current_stream.csv) document the preceding release.

The codec, panel and nonindexed operation tables below describe the preceding portable Release executable. Technical repeats on one shared Linux host measure variability. Many workloads informed development. See the [overfitting audit](OVERFITTING.md) for what changed when two heuristics were halved or doubled.

| Question | Results and protocol |
|---|---|
| Can an indexed archive serve the same intervals as AGC? | [Current results](GAPS.md#interval-checks) · [Earlier index study](RANGES.md) |
| What about persistent readers, twoBit, samtools and bedtools? | [Persistent reader](ACCESS.md) and [native intervals](NATIVE_ACCESS.md) |
| When do exact sketches save work? | [Synthetic and reference controls](INDEXED.md), [two substitution studies](COHORTS.md) and [six packed collections](STREAM.md) |
| Can rows be selected without materializing the panel? | [Subset replay and historical reader](READER.md) |
| Are the reported coordinates correct? | [Held-out roots and public alignments](GAPS.md) · [Structural](mapping_truth.csv), [pack](pack_truth.csv) and [indexed](indexed_truth.csv) results with [planted truth](planted_homology.json) |
| Does file preservation change the rankings? | [Projected panels](SPECIALISTS.md), [additional studies](INDEPENDENT.md), [originals and penalties](PENALTIES.md), [assemblies and order](ASSEMBLIES.md) |

## Byte-exact FASTA recovery

All 54 codec trials restored the standardized FASTA bytes exactly. The new and prior GNC builds produced identical unindexed archives. MBGC mode 1 was smallest on all three inputs. NAF level 1 encoded fastest. Times and peak RSS are medians. [Full results](release_summary.csv) include the range of wall times. [Raw observations](release.json) include commands and hashes.

| Collection | Codec | Bytes | Encode ms | Encode MiB | Decode ms | Decode MiB |
|---|---|---:|---:|---:|---:|---:|
| Toad | GNC pack | 18,938 | 6.1 | 8.9 | 2.7 | 6.7 |
| Toad | Prior pack | 18,938 | 7.8 | 8.9 | 3.8 | 6.6 |
| Toad | AGC | 36,066 | 54.8 | 16.7 | 2.2 | 4.1 |
| Toad | MBGC 1 | 16,110 | 54.9 | 70.2 | 16.7 | 22.1 |
| Toad | NAF 1 | 19,050 | 2.3 | 3.4 | 1.2 | 2.6 |
| Toad | gzip 6 | 38,906 | 14.0 | 2.0 | 1.3 | 1.6 |
| Col-0 | GNC pack | 38,599,535 | 21,309.3 | 916.2 | 1,245.6 | 713.3 |
| Col-0 | Prior pack | 38,599,535 | 15,009.7 | 916.1 | 1,081.9 | 713.2 |
| Col-0 | AGC | 35,818,743 | 18,419.7 | 1,048.8 | 1,020.0 | 222.5 |
| Col-0 | MBGC 1 | 34,921,023 | 26,388.9 | 2,154.9 | 6,514.1 | 728.0 |
| Col-0 | NAF 1 | 86,427,242 | 866.8 | 7.2 | 335.8 | 4.9 |
| Col-0 | gzip 6 | 101,768,755 | 66,310.6 | 2.0 | 1,242.8 | 1.8 |
| Yeast | GNC pack | 71,263,180 | 33,688.7 | 1,058.5 | 1,038.2 | 793.2 |
| Yeast | Prior pack | 71,263,180 | 35,681.2 | 1,058.7 | 958.5 | 793.0 |
| Yeast | AGC | 49,598,994 | 217,531.9 | 654.7 | 10,167.3 | 161.7 |
| Yeast | MBGC 1 | 40,484,766 | 20,860.9 | 981.7 | 5,325.9 | 601.7 |
| Yeast | NAF 1 | 83,596,204 | 629.2 | 7.2 | 290.1 | 5.0 |
| Yeast | gzip 6 | 98,009,071 | 54,914.3 | 2.0 | 977.3 | 1.8 |

## Operations on plain pack archives

Medians in milliseconds include startup and output. The workload requests one central interval per record. These results use the unindexed GNC archive. See [indexed batches](GAPS.md#interval-checks) for the separate random-access workload.

| Command | Toad | Col-0 | Yeast |
|---|---:|---:|---:|
| gnc sizes | 1.29 | 67.49 | 68.51 |
| seqkit | 16.76 | 411.06 | 88.64 |
| gnc faidx | 2.15 | 888.34 | 112.82 |
| samtools | 3.07 | 6.15 | 6.26 |
| gnc bed | 2.03 | 846.63 | 110.44 |
| bedtools | 1.26 | 4.38 | 5.70 |
| gnc composition | 3.94 | 2,600.01 | 1,428.35 |
| gnc gaps | 3.79 | 2,669.49 | 1,345.44 |
| gnc qc | 1.12 | 63.76 | 55.16 |
| gnc sketch | 4.30 | 610.52 | 305.58 |

The combined summary reuses the [panel observations](specialists.json) and [paired sketch observations](stream.json). They are counted once. The [historical reader comparison](reader.json) and [input checks for the earlier packed reader](packed.json) remain as controls. Those retired readers were not rebenchmarked. The [original manifest](ranges.json) and [new manifest](whole.json) identify the builds.

## Protocol

Linux on WSL2, Intel Core Ultra 9 275HX, GCC 15.2.0 and the portable CMake Release build. Each result includes process startup and output. A [parent process](scripts/measure_process.c) recorded elapsed wall time and maximum resident memory of the subprocess. The machine was shared and other benchmark suites ran concurrently. These are technical repeats with substantial scheduling variation. See the [CSV](release_summary.csv) for minima and maxima. Small timing differences provide weak evidence.

**Compression.** The [codec driver](scripts/benchmark_release.py) ran the same ordered collection through each program three times, reversing order on the second pass. AGC 3.2.5 took separate input files, including its reference. MBGC 2.1.6 used single-file mode 1. NAF 1.3.0 used level 1 and gzip 1.14 used level 6. AGC and MBGC requested one thread. GNC used the default `pack` and `unpack` interface. All compressed sizes include the complete archive. No program could read the source from its decode directory. Every trial required the same SHA-256 digest after recovery.

[Inputs and normalization](scripts/benchmark_large.py) use 27 [toad mitochondria](https://zenodo.org/records/14044209), three [Col-0 assemblies](https://zenodo.org/records/21628285) and 30 [yeast assemblies](https://zenodo.org/records/19046865). The first maps non-ACGTN symbols to N. The others retain every assembled row. All three use standardized positional names and one sequence line per record. These trials test exact recovery of those standardized inputs. The [native file audit](scripts/audit_native.py) checks original bytes separately. The [penalty study](PENALTIES.md) uses `cf --max`, which can store entropy-coded literals and has different query costs.

For the panel comparison, fetch the five [cohort files](COHORTS.md#direct-execution-check) into `inputs/`. Put the JARVIS3 scripts, helpers and bzip2 on PATH alongside the codec tools and `measure_process`. Run `python3 -B benchmarks/scripts/benchmark_specialists.py inputs build/panels.json`.

**Operations.** The [query driver](scripts/benchmark_operations.py) recorded three more native round trips before timing queries in alternating order. The interval requests cover up to 50 central bases per record. The samtools 1.22.1 and bedtools 2.31.1 runs used FASTA with an existing index. The index build and size are recorded separately. SeqKit 2.10.1 scanned the FASTA. Length and faidx output checks compare complete bytes. BED checks compare ordered sequence strings because the headers differ. No sequence expansion was allowed on the GNC side.

**Sketching.** The [structural replay](scripts/benchmark_stream.py) used k = 21 and s = 1,000. Each reader ran once in each of six permutations. Both direct GNC and the [full reconstruction control](scripts/full_release_control.patch) used the same hashing code and up to eight workers. Files were warmed by hashing before each trial. The prior column and [paper results](STREAM.md) use the previous index build, which already used the parallel reader.

## Reproduce

From the repository root, validate the measurements and regenerate the paper tables using Python 3.11 or later.

```sh
python3 -B benchmarks/scripts/summarize_release.py
python3 -B benchmarks/scripts/summarize_specialists.py
python3 -B benchmarks/scripts/summarize_sensitivity.py
python3 -B benchmarks/scripts/summarize_stream.py
python3 -B benchmarks/scripts/summarize_indexed.py --cohorts
python3 -B benchmarks/scripts/summarize_cache.py
python3 -B benchmarks/scripts/summarize_mapping.py
python3 -B benchmarks/scripts/summarize_provenance.py
python3 -B benchmarks/scripts/summarize_gaps.py
python3 -B benchmarks/scripts/summarize_ranges.py --whole --input benchmarks/gap_whole.json
python3 -B benchmarks/scripts/summarize_ranges.py --whole --input benchmarks/gap_whole_repeat.json
python3 -B benchmarks/scripts/summarize_ranges.py --input benchmarks/gap_ranges.json
python3 -B benchmarks/scripts/summarize_ranges.py --whole --input benchmarks/whole.json
python3 -B benchmarks/scripts/summarize_ranges.py --input benchmarks/updated_ranges.json
python3 -B benchmarks/scripts/summarize_ranges.py
python3 -B benchmarks/scripts/summarize_readahead.py
```

The [CI workflow](../.github/workflows/ci.yml) lists every summary check. Fresh measurements should use separate paths so the pinned observations remain available. The [range script](scripts/replicate_ranges.sh) builds controls and writes a separate result directory.

To rerun the synthetic checks with a local CMake build, use the commands below. The first checks nonroot symbol predictions, coordinates and strands. The second compares the common core, both directional coverage requirements and conditional identity with labelled truth.

```sh
for mode in structural pack indexed
do
  python3 -B benchmarks/scripts/benchmark_mapping_truth.py --encoding "$mode" --bin build/gnc --out-dir build/truth
done
python3 -B benchmarks/scripts/benchmark_planted_homology.py --bin build/gnc --out-dir build/truth
```

For a fresh codec run, put the tools listed above on PATH and use Linux with CMake, GCC, zlib, Zstandard, curl, GNU patch and Python 3.11+. The reverse patches build the parser and prior-index controls in a fresh directory. The new observations go in `build/`.

```sh
set -eu
mkdir -p build/tools external
build_codec() {
  cmake -S "$1" -B "$1/build" -DCMAKE_BUILD_TYPE=Release -DGNC_NATIVE_OPT=OFF
  cmake --build "$1/build" --target gnc
  cp "$1/build/gnc" "build/tools/$2"
}
mkdir build/baseline
cp -R src include packaging CMakeLists.txt build/baseline/
(cd build/baseline && patch -p1 < ../../benchmarks/scripts/prior_gaps.patch)
(cd build/baseline && patch -p1 < ../../benchmarks/scripts/prior_provenance.patch)
build_codec build/baseline gnc
mkdir build/previous
cp -R build/baseline/src include packaging CMakeLists.txt build/previous/
(cd build/previous && patch -p1 < ../../benchmarks/scripts/prior_index.patch)
build_codec build/previous gnc-before
cc -O2 benchmarks/scripts/measure_process.c -o build/tools/measure_process
export PATH="$PWD/build/tools:$PATH"
fetch() {
  curl -fL "https://zenodo.org/records/$1/files/$2" -o "external/$2"
}
fetch 7430712 Medicago_truncatula_Dryad.zip
fetch 7312296 Mobula-alfredi_mitogenome_34haplotypes_allsites_min4x.fasta
fetch 14044209 Duttaphrynus_mitogenomes.fas
for f in ATRun1_flye_assembly.fa.gz ATRun2_flye_assembly.fa.gz ATRun3_hifiasm_curated_assembly.fa.gz
do
  fetch 21628285 "$f"
done
fetch 19046865 Final_assemblies.zip
python3 -B benchmarks/scripts/benchmark_release.py external external build/release.json --prior
```

To repeat the earlier three-reader sketch test, continue in the same shell. The [input driver](scripts/benchmark_independent.py) checks the source files in order, hence the two additional files before the toad panel in the codec run.

```sh
mkdir -p build/full build/stream
cp -R src include packaging CMakeLists.txt build/stream/
(cd build/stream && patch -p1 < ../../benchmarks/scripts/prior_gaps.patch)
cp -R build/stream/src include packaging CMakeLists.txt build/full/
(cd build/full && patch -p1 < ../../benchmarks/scripts/full_release_control.patch)
build_codec build/full full
cp build/tools/gnc build/tools/prior
build_codec build/stream direct
cp build/tools/measure_process build/tools/measure
fetch 13855346 ScRAPdb_20240610_mitochondrial_genome.tar.gz
for h in 1 2
do
  fetch 22108524 "ddCocGroe1.1.hap$h.fa.gz"
done
fetch 1163382 Worm_PB.tar.gz
fetch 11056291 Euphorbia_jolkinii_plastome.fas
python3 -B benchmarks/scripts/benchmark_stream.py build/tools external build/sketch.json
```
