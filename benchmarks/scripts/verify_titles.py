#!/usr/bin/env python3
"""Measure a title sidecar only for the unwrapped LF-terminated benchmark FASTA."""
import argparse
import csv
import gzip
import json
import subprocess
import tempfile
from pathlib import Path

from benchmark_attack import sha, writefa
from cohorts import benchmark_inputs


def check(tmp, rows, record):
    src, arc, titles = (tmp / p for p in ("in.fa", "seq.gnc", "titles.gz"))
    writefa(src, rows)
    if sha(src) != record["fasta_sha256"]:
        raise ValueError("Input mismatch")
    with src.open("rb") as f:
        headers = b"".join(line for line in f if line.startswith(b">"))
    titles.write_bytes(gzip.compress(headers, compresslevel=9, mtime=0))
    subprocess.run(["./gnc", "c", "--max", "--aligned", "-t", "1", src, arc], check=True)
    if sha(arc) != record["storage"]["gnc"]["rows.gnc"][1]:
        raise ValueError("Archive mismatch")
    # Restore solely from the archive and compressed titles.
    decoded = tmp / "decoded.fa"
    subprocess.run(["./gnc", "d", arc, decoded], check=True)
    restored = tmp / "restored.fa"
    with gzip.open(titles) as names, decoded.open("rb") as seq, restored.open("wb") as out:
        for line in seq:
            out.write(next(names) if line.startswith(b">") else line)
        if names.read():
            raise ValueError("Unused titles")
    if sha(restored) != record["fasta_sha256"]:
        raise ValueError("Layout or content mismatch")
    return [titles.stat().st_size, sha(titles), arc.stat().st_size + titles.stat().st_size,
            sha(restored)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prior = json.loads((Path(__file__).resolve().parents[1] / "cohorts.json").read_text())
    with args.output.open("w", newline="") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow("input title_bytes title_sha256 total_bytes restored_sha256".split())
        for name, rows, _ in benchmark_inputs(args.inputs):
            with tempfile.TemporaryDirectory() as work:
                table.writerow([name, *check(Path(work), rows, prior["results"][name])])


if __name__ == "__main__":
    main()
