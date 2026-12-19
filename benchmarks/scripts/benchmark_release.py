"""Paired native, external compressor and direct query measurements."""
import argparse
import json
import platform
import shutil
import tempfile
from pathlib import Path

from benchmark_large import METHODS, measure, prepare, sha
from benchmark_operations import ROOT, TOOLS, measure as queries

# Use the same input and destination convention as pack/unpack.
METHODS["pack"] = ("gnc pack in.fa rows.gnc", "rows.gnc", "gnc unpack rows.gnc dest", "dest/in.fa")
METHODS["prior"] = tuple(s.replace("gnc ", "gnc-before ", 1) if s.startswith("gnc ") else s
                         for s in METHODS["pack"])
METHODS["gzip"] = ("gzip -k -n -6 in.fa", "in.fa.gz", "gzip -dc in.fa.gz", None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assemblies", type=Path)
    parser.add_argument("panels", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prior", action="store_true", help="also measure gnc-before on PATH")
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("repeat must be positive")
    methods = ["pack", "agc", "mbgc-1", "naf-1", "gzip"]
    tools = [*TOOLS, "agc", "mbgc", "ennaf", "unnaf", "gzip"]
    if args.prior:
        methods.append("prior")
        tools.append("gnc-before")
    scripts = Path(__file__).parent
    sources = [*sorted((ROOT / "src").glob("*")), Path(__file__),
               *(scripts / ("benchmark_" + name + ".py") for name in ("operations", "large", "specialists"))]
    report = dict(platform=platform.platform(), binaries={name: sha(shutil.which(name)) for name in tools},
                  sources={str(p.resolve().relative_to(ROOT)): sha(p) for p in sources}, results={})
    for name in ("toad", "plant", "yeast"):
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            samples, info = prepare(args.panels if name == "toad" else args.assemblies, name, work)
            report["results"][name] = info
            trials = info["codecs"] = []
            for i in range(args.repeat):
                for tool in (methods if i % 2 == 0 else reversed(methods)):
                    trial = measure(work, tool, samples, info["fasta_sha256"])
                    print(name, tool, trial["bytes"], trial["encode"], trial["decode"], flush=True)
                    trials.append(trial)
                    args.output.write_text(json.dumps(report, separators=(",", ":")) + "\n")
            queries(work, name, info, args.repeat)
            if any(t["sha256"] != info["archive"] for t in trials if t["tool"] in ("pack", "prior")):
                raise ValueError("archive bytes changed")
            args.output.write_text(json.dumps(report, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
