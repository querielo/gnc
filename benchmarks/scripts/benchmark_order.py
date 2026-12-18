#!/usr/bin/env python3
"""Check GNC against both MBGC modes across every cyclic toad row order."""
import argparse
import json
import shutil
import tempfile
from pathlib import Path

from benchmark_large import independent, measure, sha, writefa


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    tools = ["gnc-before", "gnc", "mbgc", "measure_process"]
    report = dict(driver=sha(__file__), binaries={k: sha(shutil.which(k)) for k in tools}, orders=[])
    rows = next(rows for label, rows, _ in independent(args.folder) if label == "toad-mt")
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        (work / "files").write_text("in.fa\n")
        for i in range(len(rows)):
            src = work / "in.fa"
            writefa(src, rows[i:] + rows[:i])
            digest = sha(src)
            results = {}
            for tool in ("gnc-before", "gnc", "mbgc-1", "mbgc-3"):
                run = measure(work, tool, [], digest)
                results[tool] = {k: run[k] for k in ("bytes", "sha256", "restored")}
            report["orders"].append(dict(first=i, fasta_sha256=digest, results=results))
    args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
