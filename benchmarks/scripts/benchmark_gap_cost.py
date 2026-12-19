"""Separate changes in coordinate assignment from representation and export costs."""
import argparse
from itertools import permutations
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from benchmark_provenance import planted, sha, timed, writefa
from benchmark_stream import extension_bytes
from benchmark_gaps import gapped

BUILDS = ("gnc-prior", "gnc-parse-only", "gnc")


def run(folder, rows):
    src = folder / "in.fa"
    writefa(src, rows)
    digest = sha(src)
    results = {}
    for turn, order in enumerate(permutations(BUILDS)):
        for tool in order:
            archive = folder / f"{tool}.gnc"
            enc = timed(folder, f"{tool} pack --index in.fa {archive.name}")
            dec = timed(folder, f"{tool} unpack {archive.name} restored")
            if sha(folder / "restored/in.fa") != digest:
                raise ValueError(f"{tool} recovery")
            cov = timed(folder, f"{tool} coverage --zero-decode {archive.name} --provenance map.tsv")
            item = results.setdefault(tool, dict(archive=sha(archive), size=archive.stat().st_size,
                                                 index=extension_bytes(archive), mapping=sha(folder / "map.tsv"),
                                                 trials=[]))
            if item["archive"] != sha(archive) or item["mapping"] != sha(folder / "map.tsv"):
                raise ValueError("nondeterministic output")
            item["trials"].append([turn, *enc, *dec, *cov])
    if results["gnc"]["mapping"] != results["gnc-parse-only"]["mapping"]:
        raise ValueError("optimizations changed coordinates")
    # Old readers can skip the extension. New readers must handle older directories.
    subprocess.run(["gnc-prior", "unpack", "gnc.gnc", "old"], cwd=folder, check=True)
    if sha(folder / "old/in.fa") != digest:
        raise ValueError("old reader")
    for tool in BUILDS:
        output = subprocess.check_output(["gnc", "faidx", "--zero-decode", f"{tool}.gnc",
                                          *[f"S{i}:1-{len(s)}" for i, s in enumerate(rows)]], cwd=folder)
        if ["".join(r.splitlines()[1:]) for r in output.decode().split(">")[1:]] != rows:
            raise ValueError("indexed bases")
    return dict(input=digest, builds=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(driver=sha(__file__), binaries={t: sha(shutil.which(t)) for t in BUILDS}, results={})
    for group, n in (("repeat", 12), ("held", 32)):
        for i in range(n):
            rows = planted(91013+i)[0] if group == "repeat" else gapped(230001+i, True)[0]
            with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
                report["results"][f"{group}-{i}"] = run(Path(tmp), rows)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
