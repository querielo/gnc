#!/usr/bin/env python3
"""Check file size on three additional windows after freezing the encoder."""
import argparse
import json
import shutil
import tempfile
from pathlib import Path

from benchmark_specialists import METHODS, sha, trial, writefa
from cohorts import SOURCES, datasets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    scripts = Path(__file__).resolve().parent
    methods = ["native", "mbgc-1", "mbgc-3", "naf-1", "naf-22"]
    tools = "gnc measure_process mbgc ennaf unnaf".split()
    starts = (4000000, 5000000, 6000000)
    report = dict(sources=SOURCES, starts=starts, source=sha(scripts.parents[1] / "src/gnc.cpp"),
                  scripts={f: sha(scripts / f) for f in
                           ("benchmark_windows.py", "benchmark_specialists.py", "cohorts.py")},
                  binaries={tool: sha(shutil.which(tool)) for tool in tools},
                  methods={m: METHODS[m] for m in methods}, results={})
    for name, rows, info in datasets(args.inputs, starts):
        if not name.startswith("fly-"):
            continue
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            writefa(work / "in.fa", rows)
            digest = sha(work / "in.fa")
            trials = [trial(work, m, rows, digest) for m in methods]
            report["results"][name] = dict(info, fasta_sha256=digest, trials=trials)
            print(name, [t["bytes"] for t in trials], flush=True)
    args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
