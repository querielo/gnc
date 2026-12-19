#!/usr/bin/env python3
"""Isolate structural penalties by disabling the optional carrier candidate."""
import argparse
import json
import tempfile
from pathlib import Path

from benchmark_holdout import FILES, fresh, writefa
from benchmark_penalty import FIXED, METHODS, measure, report, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    for method in FIXED:
        command, *rest = METHODS[method]
        METHODS[method] = (command.replace("--max", "--max --no-panel"), *rest)
    data = report(__file__, FIXED)
    for name in FILES:
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            writefa(work / "in.fa", fresh(args.folder, name)[0])
            digest = sha(work / "in.fa")
            (work / "files").write_text("in.fa\n")
            runs = [measure(work, t, [], digest) for t in FIXED]
            data["results"][name] = dict(fasta_sha256=digest, trials=runs)
            print(name, [t["bytes"] for t in runs], flush=True)
    args.output.write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    main()
