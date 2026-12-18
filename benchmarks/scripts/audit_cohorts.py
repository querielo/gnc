#!/usr/bin/env python3
"""Check route, window counts and root invariance independently of the timed adapter."""
import argparse
import csv
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path
from statistics import median

from benchmark_attack import sha, writefa
from cohorts import benchmark_inputs


def affected(root, row):
    # Mark window starts directly, including differences involving N.
    marks = bytearray(len(root) - 20)
    for i, (a, b) in enumerate(zip(root, row)):
        if a != b:
            lo, hi = max(0, i - 20), min(len(marks), i + 1)
            marks[lo:hi] = b"\x01" * (hi - lo)
    return sum(marks)


def audit(tmp, name, rows, record):
    src, arc = tmp / "input.fa", tmp / "rows.gnc"
    writefa(src, rows)
    subprocess.run(["./gnc", "c", "-t", "1", "--max", "--index", "--aligned", src, arc], check=True)
    if sha(src) != record["fasta_sha256"] or sha(arc) != record["storage"]["gnc"]["rows.gnc"][1]:
        raise ValueError(f"{name} archive mismatch")
    result = json.loads(subprocess.check_output(["./gnc", "sketch", arc, "-k", "21", "-s", "1000"]))
    hashes = [" ".join(map(str, r["hashes"])) + "\n" for r in result["sketches"]]
    if hashlib.sha256("".join(hashes).encode()).hexdigest() != record["sketch_sha256"]:
        raise ValueError(f"{name} CLI sketch mismatch")
    # Query the native archive directly, preserving the original labels.
    paths = tmp / "files"
    paths.write_text(str(src) + "\n")
    subprocess.run(["./gnc", "cf", "-t", "1", "--max", "-I", paths, arc], check=True)
    native = json.loads(subprocess.check_output(["./gnc", "sketch", arc, "-k", "21", "-s", "1000"]))
    if not native["zero_sequence_decode"] or (
            [r["hashes"] for r in native["sketches"]] != [r["hashes"] for r in result["sketches"]]):
        raise ValueError(f"{name} native sketch mismatch")
    counts = [affected(rows[0], row) for row in rows[1:]]
    return [name, result["sketch_strategy"], min(counts), median(counts), max(counts),
            100 * sum(counts) / (len(counts) * (len(rows[0]) - 20))], hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    results = json.loads(args.raw.read_text())["results"]
    with tempfile.TemporaryDirectory() as tmp, args.output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("input strategy min_D median_D max_D mean_affected_percent".split())
        for name, rows, metadata in benchmark_inputs(args.folder):
            stats, hashes = audit(Path(tmp), name, rows, results[name])
            if metadata["root"]:
                hashes[0], hashes[64] = hashes[64], hashes[0]
                if hashes != original:
                    raise ValueError(f"{name} root swap changed sketches")
            else:
                original = hashes
            writer.writerow(stats)


if __name__ == "__main__":
    main()
