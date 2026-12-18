#!/usr/bin/env bash
# Keep all input, build and result paths separate from published measurements.
set -euo pipefail
cd "$(dirname "$0")/../.."
for tool in agc samtools bgzip cmake cc patch python3 curl; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
mkdir -p build
work=$(mktemp -d "$PWD/build/replication.XXXXXXXX")
data=${GNC_DATA:-"$PWD/external"}
mkdir -p "$data" "$work/prior" "$work/results"
out="$work/results"
echo "Replication output $out"
{
    uname -smr
    lscpu
    df -Th /var/tmp
    c++ --version
    samtools --version
    bgzip --version
    agc getctg 2>&1 || true
} > "$out/host.txt"
cp -R src include packaging CMakeLists.txt "$work/prior/"
patch -d "$work/prior" -p1 < benchmarks/scripts/prior_gaps.patch
build() {
    cmake -S "$1" -B "$work/$2-build" -DGNC_NATIVE_OPT=OFF -DCMAKE_BUILD_TYPE=Release
    cmake --build "$work/$2-build" --target gnc -j 2
    cp "$work/$2-build/gnc" "$work/$2"
}
build "$work/prior" gnc-prior
build . gnc
cp src/parse.inc "$work/prior/src/parse.inc"
build "$work/prior" gnc-parse-only
cc -O2 benchmarks/scripts/measure_process.c -o "$work/measure_process"
export PATH="$work:$PATH"
fetch() {
    if [[ ! -s "$data/$1" ]]; then
        curl -fsSL --retry 3 "$2/$1" -o "$work/$1"
        mv "$work/$1" "$data/$1"
    fi
}
fetch FileS1_Poales3_alignment_2022_11_29.fasta https://zenodo.org/records/7618370/files
fetch Concatenated_mitochondrial_genes.fasta https://zenodo.org/records/11651815/files
fetch Alignment_ITS_SSU.fas https://zenodo.org/records/5092168/files
fetch Final_TR_combined_aligned_CORE_12052023.fas https://zenodo.org/records/10266656/files
for a in droSim1 droSec1; do
    fetch "$a.fa.gz" "https://hgdownload.soe.ucsc.edu/goldenPath/$a/bigZips"
done
scripts=benchmarks/scripts
python3 -B - "$data" <<'PY'
from pathlib import Path
import subprocess, sys
sys.path.insert(0, "benchmarks/scripts")
from benchmark_gaps import AXT, sha
for path, digest in AXT.values():
    target = Path(sys.argv[1]) / (Path(path).name + ".prefix")
    if not target.exists():
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/" + path
        with subprocess.Popen(["curl", "-fsSL", "--retry", "3", "--range", "0-2097151", url],
                              stdout=subprocess.PIPE) as proc:
            prefix = proc.stdout.read(2097152)
        import hashlib
        if hashlib.sha256(prefix).hexdigest() != digest:
            raise ValueError(path)
        target.write_bytes(prefix)
    if sha(target) != digest:
        raise ValueError(path)
PY
python3 -B "$scripts/benchmark_gaps.py" "$data" "$out/gaps.json"
python3 -B "$scripts/benchmark_gap_cost.py" "$out/gap_cost.json"
python3 -B "$scripts/summarize_gaps.py" --folder "$out"
python3 -B "$scripts/benchmark_whole.py" "$data" "$out/whole.json"
python3 -B "$scripts/summarize_ranges.py" --whole --input "$out/whole.json"
echo "Checked results in $out"
