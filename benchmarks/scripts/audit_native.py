#!/usr/bin/env python3
"""Check the current native build against all twenty previous file digests."""
import argparse
import json
import shutil
import tempfile
from itertools import chain
from pathlib import Path

from benchmark_independent import independent, native_trial, published, sha, writefa
from benchmark_large import assemblies, timed


def originals(folder, name):
    """Preserve file bytes, qualifying basenames because the two yeast platforms reuse names."""
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        digests = {}
        for file, data in assemblies(folder, name):
            basename = file.removesuffix(".gz") if name == "plant" else file.replace("/", "_")
            src = work / basename
            src.write_bytes(data)
            digests[basename] = sha(src)
            del data
        (work / "files").write_text("\n".join(digests) + "\n")
        enc = timed(work, "gnc cf --max -t 1 -I files a.gnc")
        dst = work / "decode"
        dst.mkdir()
        archive = (work / "a.gnc").rename(dst / "a.gnc")
        dec = timed(dst, "gnc df a.gnc dest")
        if {p.name: sha(p) for p in (dst / "dest").iterdir()} != digests:
            raise ValueError(f"{name} source file changed")
        print(name, len(digests), archive.stat().st_size, flush=True)
        return dict(files=digests, archive_sha256=sha(archive), bytes=archive.stat().st_size,
                    encode=enc, decode=dec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("external", type=Path)
    parser.add_argument("published", type=Path)
    parser.add_argument("assemblies", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    bench = Path(__file__).resolve().parents[1]
    prior = json.loads((bench / "independent.json").read_text())
    report = dict(source=sha(bench.parent / "src/gnc.cpp"), driver=sha(__file__),
                  binary=sha(shutil.which("gnc")), results={})
    for name, data, _ in chain(independent(args.external), published(args.published)):
        record = prior["results"][name]
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            (work / "files").write_text("in.fa\n")
            src = work / "in.fa"
            if isinstance(data, bytes):
                src.write_bytes(data)
            else:
                writefa(src, data)
            if sha(src) != record["fasta_sha256"]:
                raise ValueError(f"{name} input changed")
            trial = native_trial(work, "gnc", record["fasta_sha256"])
        prev = next(t for t in record["trials"] if t["method"] == "gnc")
        trial["delta_bytes"] = trial["bytes"] - prev["bytes"]
        report["results"][name] = trial
        print(name, prev["bytes"], trial["bytes"], flush=True)
    report['collections'] = {name: originals(args.assemblies, name) for name in ('plant', 'yeast')}
    args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
