#!/usr/bin/env python3
"""Check all codecs on original bytes, retaining any failed exactness checks."""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path

from benchmark_holdout import FILES, SPECIALISTS, TOOLS, fresh
from benchmark_layout import check
from benchmark_penalty import NATIVE, check_selection, measure, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = report(__file__, TOOLS)
    for name in FILES:
        originals = fresh(args.folder, name)[2]
        raw = b"".join(originals.values())
        digest = hashlib.sha256(raw).hexdigest()
        width = len(raw.split(b"\n", 2)[1].rstrip(b"\r"))
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            (work / "in.fa").write_bytes(raw)
            (work / "files").write_text("in.fa\n")
            runs = [measure(work, t, [], digest) for t in NATIVE]
            check_selection(runs)
        checks = [check(raw, t, width) for t in SPECIALISTS]
        data["results"][name] = dict(fasta_sha256=digest, input_bytes=len(raw), width=width,
                                     trials=runs, specialists=checks)
        print(name, [(r["tool"], r["bytes"]) for r in runs],
              [(r["method"], r.get("bytes"), r.get("exact")) for r in checks], flush=True)
        args.output.write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    main()
