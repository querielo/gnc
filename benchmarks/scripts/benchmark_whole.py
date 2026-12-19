"""Whole-assembly replication with both AGC retrieval commands set to one worker."""
import argparse
import gzip
import json
from pathlib import Path
import tempfile

from benchmark_large import commands, sha, timed
from benchmark_ranges import build, build_one, manifest, queries

SOURCES = {
    "droSim1": "b649f62a05c3027165cc9f9fbe27749a758c9ccf524655457022c3485e2d0aa0",
    "droSec1": "32bb875737252074a9012e0a5085f221d61134b2625512890c45d0c5ab57af84",
}


def run(folder, work):
    lengths = []
    samples = []
    with (work / "in.fa").open("wb") as out:
        for name, digest in SOURCES.items():
            source = folder / (name + ".fa.gz")
            if sha(source) != digest:
                raise ValueError(f"{name} download changed")
            samples.append(name + ".fa")
            with gzip.open(source) as stream, (work / samples[-1]).open("wb") as split:
                for record in stream.read().split(b">")[1:]:
                    seq = b"".join(record.splitlines()[1:]).upper()
                    if not seq or seq.translate(None, b"ACGTN"):
                        raise ValueError("unexpected symbols")
                    data = f">S{len(lengths)}\n".encode() + seq + b"\n"
                    split.write(data)
                    out.write(data)
                    lengths.append(len(seq))
    info = dict(fasta_sha256=sha(work / "in.fa"), records=len(lengths), bases=sum(lengths),
                input_bytes=(work / "in.fa").stat().st_size, longest=max(lengths))
    print(info, flush=True)
    enc, _, dec, _ = commands("agc", samples)
    info["FASTA"] = build_one(work, "samtools faidx in.fa", "in.fa.fai")
    info["Old"] = build_one(work, "gnc-prior pack --index in.fa old.gnc", "old.gnc")
    info["AGC"] = build_one(work, enc, "a.agc")
    timed(work, dec, "agc.fa")
    build(work, info)
    print("All archives restored", flush=True)
    return queries(work, info, agc_threads=1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = manifest()
    report.update(driver=sha(__file__), assemblies=SOURCES, agc_threads=1)
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        report["results"]["whole_fly"] = run(args.folder, Path(tmp))
    args.output.write_text(json.dumps(report, indent=2) + "\n")
