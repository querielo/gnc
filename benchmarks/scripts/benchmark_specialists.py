#!/usr/bin/env python3
"""Measure standalone FASTA archives and verify decoding in an empty directory."""
import argparse
import json
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

from benchmark_indexed import order, sha, writefa
from cohorts import SOURCES, benchmark_inputs

# Encoder, complete archive, decoder, output path (None for stdout).
METHODS = {
    "gnc": ("gnc c --max --aligned -t 1 in.fa a.gnc", "a.gnc", "gnc d a.gnc out.fa", "out.fa"),
    "native": ("gnc cf --max -t 1 -I files a.gnc", "a.gnc", "gnc df a.gnc dest", "dest/in.fa"),
}
for name, options in (("agc", ""), ("agc-large", "-s 150000 -b 128")):
    METHODS[name] = (f"agc create -t 1 -c {options} -o a.agc ref.fa tail.fa", "a.agc",
                     "agc getcol -t 1 -l 2000000 a.agc", None)
for mode in (1, 3):
    METHODS[f"mbgc-{mode}"] = (f"mbgc c -t 1 -m {mode} -i in.fa a.mbgc", "a.mbgc",
                              "mbgc d -t 1 a.mbgc dest", "dest/in.fa")
for level in (1, 22):
    METHODS[f"naf-{level}"] = (f"ennaf --temp-dir . -{level} in.fa -o a.naf", "a.naf",
                              "unnaf a.naf", None)
for level in (9, 25):
    METHODS[f"jarvis-{level}"] = (f"JARVIS3.sh -fa -l {level} -t 1 -i in.fa", "in.fa.tar",
                                 "JARVIS3.sh -fa -d -t 1 -i in.fa.tar", "in.fa.tar.out")


METHODS["structural"] = ("gnc cf --max --no-panel -t 1 -I files a.gnc", "a.gnc",
                         "gnc df a.gnc dest", "dest/in.fa")


def timed(cwd, command, stdout=None):
    with (cwd / (stdout or "log")).open("wb") as stream:
        subprocess.run(["measure_process", "time", *command.split()], cwd=cwd,
                       stdout=stream, check=True)
    wall, rss = (cwd / "time").read_text().split()
    return [round(float(wall), 4), int(rss)]


def trial(work, method, rows, digest):
    encode, archive, decode, output = METHODS[method]
    with tempfile.TemporaryDirectory(dir=work) as folder:
        src = Path(folder)
        for file in ("ref.fa", "tail.fa") if method.startswith("agc") else ("in.fa",):
            os.link(work / file, src / file)
        if method in ("native", "structural"):
            (src / "files").write_text("in.fa\n")
        enc = timed(src, encode)
        dst = src / "decode"
        dst.mkdir()
        (src / archive).rename(dst / archive)
        size = (dst / archive).stat().st_size
        checksum = sha(dst / archive)
        dec = timed(dst, decode, None if output else "out.fa")
        result = dst / (output or "out.fa")
        exact = sha(result) == digest
        if not exact and method != "gnc":
            raise ValueError(f"{method} failed byte-exact reconstruction")
        if not exact:
            records = result.read_text().split(">")
            if records[0] or ["".join(r.splitlines()[1:]) for r in records[1:]] != rows:
                raise ValueError(f"{method} changed sequence bytes or record order")
        return dict(method=method, bytes=size, sha256=checksum, fasta_exact=exact,
                    encode=enc, decode=dec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prior = json.loads((Path(__file__).resolve().parents[1] / "cohorts.json").read_text())
    tools = ("gnc measure_process agc mbgc ennaf unnaf JARVIS3.sh JARVIS3 "
             "SplitFastaStreamsJ3 MergeFastaStreamsJ3 bzip2").split()
    hashes = {tool: sha(shutil.which(tool)) for tool in tools}
    if hashes["gnc"] != prior["binaries"]["gnc"]:
        print("Different GNC build from the published run", flush=True)
    report = dict(platform=platform.platform(), binaries=hashes, sources=SOURCES,
                  driver=sha(__file__), source=sha(Path(__file__).resolve().parents[2] / "src/gnc.cpp"),
                  methods=METHODS, results={})
    for i, (name, rows, _) in enumerate(benchmark_inputs(args.inputs)):
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            writefa(work / "in.fa", rows)
            digest = sha(work / "in.fa")
            if digest != prior["results"][name]["fasta_sha256"]:
                raise ValueError(f"{name} differs from the sketch experiment")
            with (work / "in.fa").open("rb") as f:
                (work / "ref.fa").write_bytes(f.readline() + f.readline())
                (work / "tail.fa").write_bytes(f.read())
            trials = []
            report["results"][name] = dict(fasta_sha256=digest, trials=trials)
            for rep in range(3):
                for method in order(list(METHODS)[:8], 3*i + rep):
                    trials.append(trial(work, method, rows, digest))
            # The shell wrapper launches helper processes. Size controls only.
            for level in ([9, 25] if not name.endswith("-swap") else [9]):
                trials.append(trial(work, f"jarvis-{level}", rows, digest))
            trials.append(trial(work, "structural", rows, digest))
            print(name, [(r["method"], r["bytes"], r["fasta_exact"])
                         for r in trials[:8] + trials[24:]], flush=True)
            args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
