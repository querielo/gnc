"""Separate changes to the parse from changes to the interval directory."""
import argparse
import json
from pathlib import Path
import tempfile

from benchmark_ranges import CASES, extension_bytes, sha, timed
from range_inputs import fixture


def payload(path):
    # Both indexed writers use CRC32 and a canonical extension length.
    length = extension_bytes(path)
    data = path.read_bytes()
    if data[7:9] != b"\x00\x01" or not length:
        raise ValueError("unexpected indexed container")
    return data[9 + (length.bit_length() + 6) // 7 + length:-4]


def run(work, info):
    archive = work / "ablation.gnc"
    timed(work, "gnc-parse-only pack --index in.fa ablation.gnc")
    timed(work, "gnc unpack ablation.gnc parse-check")
    recovered = sha(work / "parse-check/in.fa")
    size, index = archive.stat().st_size, extension_bytes(archive)
    if recovered != info["fasta_sha256"]:
        raise ValueError("ablation recovery")
    if not (work / "block.gnc").exists():
        timed(work, "gnc pack --index in.fa block.gnc")
    if payload(archive) != payload(work / "block.gnc"):
        raise ValueError("native payload changed")
    return dict(bytes=size, index=index, restored=recovered, sha256=sha(archive))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("ranges", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    base = json.loads(args.ranges.read_bytes())["results"]
    results = {}
    for case in CASES:
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            fixture(args.folder, case, Path(tmp))
            results[case] = run(Path(tmp), base[case])
    args.output.write_text(json.dumps(results, indent=2) + "\n")
