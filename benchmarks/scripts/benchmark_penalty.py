#!/usr/bin/env python3
"""Compare the two fixed structural penalties and automatic selection."""
import argparse
import json
import platform
import shutil
import tempfile
from pathlib import Path

from benchmark_large import METHODS, commands, measure, prepare, sha

FIXED = ("fixed6", "fixed3")
AUTO = "gnc"
NATIVE = (*FIXED, AUTO)
ROOT = Path(__file__).resolve().parents[2]

for label in FIXED:
    encode, *rest = commands(AUTO, [])
    METHODS[label] = (encode.replace("--max", "--max --penalty " + label[-1]), *rest)


def report(driver, tools):
    binaries = {"measure_process"}
    for tool in tools:
        enc, _, dec, _ = commands(tool, ["ref.fa"])
        binaries.update([enc.split()[0], dec.split()[0]])
    return dict(platform=platform.platform(), driver=sha(driver), source=sha(ROOT / "src/gnc.cpp"),
                binaries={k: sha(shutil.which(k)) for k in sorted(binaries)}, results={})


def check_selection(trials):
    runs = {t["tool"]: t for t in trials}
    best = min(runs[t]["bytes"] for t in FIXED)
    if runs[AUTO]["bytes"] != best or runs[AUTO]["sha256"] not in {runs[t]["sha256"] for t in FIXED}:
        raise ValueError("Automatic selection failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("name", choices=("plant", "yeast"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = report(__file__, NATIVE)
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        samples, info = prepare(args.folder, args.name, work)
        data["results"][args.name] = info
        info["trials"] = []
        for tool in NATIVE:
            trial = measure(work, tool, samples, info["fasta_sha256"])
            info["trials"].append(trial)
            print(args.name, tool, trial["bytes"], trial["encode"], trial["decode"], flush=True)
            args.output.write_text(json.dumps(data) + "\n")
        check_selection(info["trials"])
