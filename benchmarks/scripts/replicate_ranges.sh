#!/usr/bin/env bash
# Run from a clean source checkout on Linux. No root privileges or global cache drops.
set -euo pipefail
cd "$(dirname "$0")/../.."
for tool in agc samtools bgzip curl cmake cc patch python3; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
mkdir -p build external
work=$(mktemp -d "$PWD/build/ranges.XXXXXXXX")
data=${GNC_DATA:-"$PWD/external"}
mkdir -p "$data"
echo "Replication directory $work"
{
    uname -smr
    lscpu
    df -Th /var/tmp
    cmake --version
    c++ --version
    samtools --version
    bgzip --version
    agc getctg 2>&1 || true
} > "$work/host.txt"

# Keep the old implementation out of the release build.
mkdir "$work/previous"
cp -R src include packaging CMakeLists.txt "$work/previous/"
patch -d "$work/previous" -p1 < benchmarks/scripts/prior_gaps.patch
if [[ ${GNC_HISTORICAL:-0} == 1 ]]; then
    cp -R "$work/previous" "$work/current"
    patch -d "$work/previous" -p1 < benchmarks/scripts/prior_provenance.patch
    patch -d "$work/previous" -p1 < benchmarks/scripts/prior_index.patch
fi
for target in previous current; do
    src=.
    if [[ -d "$work/$target/src" ]]; then src="$work/$target"; fi
    cmake -S "$src" -B "$work/$target/build" -DGNC_NATIVE_OPT=OFF -DCMAKE_BUILD_TYPE=Release
    cmake --build "$work/$target/build" --target gnc -j 2
done
cp "$work/previous/build/gnc" "$work/gnc-prior"
cp "$work/current/build/gnc" "$work/gnc"
cc -O2 benchmarks/scripts/measure_process.c -o "$work/measure_process"
export PATH="$work:$PATH"

fetch() {
    if [[ ! -s "$data/$1" ]]; then
        curl -fLsS --retry 3 "${@:2}" -o "$work/$1"
        mv "$work/$1" "$data/$1"
    fi
}
zenodo() {
    fetch "$2" "https://zenodo.org/records/$1/files/$2"
}
zenodo 7430712 Medicago_truncatula_Dryad.zip
zenodo 7312296 Mobula-alfredi_mitogenome_34haplotypes_allsites_min4x.fasta
zenodo 14044209 Duttaphrynus_mitogenomes.fas
for f in ATRun1_flye_assembly.fa.gz ATRun2_flye_assembly.fa.gz ATRun3_hifiasm_curated_assembly.fa.gz; do
    zenodo 21628285 "$f"
done
zenodo 19046865 Final_assemblies.zip
zenodo 1163382 Worm_PB.tar.gz
zenodo 13855346 ScRAPdb_20240610_mitochondrial_genome.tar.gz
zenodo 11056291 Euphorbia_jolkinii_plastome.fas
for a in droYak2 droEre1 cb3 caeRem3; do
    fetch "$a.prefix.gz" --range 0-2097151 "https://hgdownload.soe.ucsc.edu/goldenPath/$a/bigZips/$a.fa.gz"
done
python3 -B benchmarks/scripts/benchmark_ranges.py "$data" "$work/ranges.json"
python3 -B benchmarks/scripts/summarize_ranges.py --input "$work/ranges.json"
if [[ ${GNC_HISTORICAL:-0} != 1 ]]; then
    echo "Results and host details in $work"
    exit 0
fi
python3 -B benchmarks/scripts/benchmark_readahead.py "$data" "$work/readahead.json"
python3 -B benchmarks/scripts/summarize_readahead.py --input "$work/readahead.json"
# Change only the parser in the previous source tree, keeping its old index.
cp "$work/current/src/parse.inc" "$work/previous/src/parse.inc"
cmake --build "$work/previous/build" --target gnc -j 2
cp "$work/previous/build/gnc" "$work/gnc-parse-only"
python3 -B benchmarks/scripts/benchmark_parse.py "$data" "$work/ranges.json" "$work/parse.json"
python3 -B benchmarks/scripts/benchmark_sizes.py "$data" "$work/ranges.json" "$work/sizes.json"
python3 -B benchmarks/scripts/summarize_ranges.py --input "$work/ranges.json" --sizes "$work/sizes.json" --parse "$work/parse.json"
echo "Results and host details in $work"
