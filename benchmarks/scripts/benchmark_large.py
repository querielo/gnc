#!/usr/bin/env python3
"""Measure standalone files, including all references. No alignment or filtering."""
import argparse
import gzip
import json
import platform
import shutil
import tempfile
from pathlib import Path
from zipfile import ZipFile

from benchmark_independent import independent
from benchmark_specialists import METHODS, sha, timed, writefa

SOURCES = {
    "ATRun1_flye_assembly.fa.gz": "c7d953d8fec1eaeec56976d41f731655be49d456a729bba53c824823f2a0d414",
    "ATRun2_flye_assembly.fa.gz": "d69ec0ee1db9fc02031e659197b157d22d5de972423f46420f546d89232cb9f3",
    "ATRun3_hifiasm_curated_assembly.fa.gz": "2be12e258b033c3fa336ad64a9272e807d050f2b6be587784a1bfccad9c4790d",
    "Final_assemblies.zip": "58b0a568451e4253142d67d64974cc0eeca5603eba4b528aa1f60633e52c853f",
}


def assemblies(folder, name):
    def checked(filename):
        path = folder / filename
        if sha(path) != SOURCES[filename]:
            raise ValueError(filename)
        return path

    if name == "plant":
        for file in SOURCES:
            if file.endswith(".gz"):
                with gzip.open(checked(file)) as f:
                    yield file, f.read()
    else:
        with ZipFile(checked("Final_assemblies.zip")) as z:
            files = [f for f in z.namelist() if f.startswith("Final_assemblies/")
                     and f.endswith(".purged.fasta")]
            if len(files) != 30:
                raise ValueError("Unexpected yeast collection")
            for file in sorted(files, key=lambda f: (Path(f).name, f)):
                yield file, z.read(file)


def prepare(folder, name, work):
    src = work / "in.fa"
    samples = []
    if name == "toad":
        rows = next(rows for label, rows, _ in independent(folder) if label == "toad-mt")
        writefa(src, rows)
        with src.open("rb") as f:
            (work / "ref.fa").write_bytes(f.readline() + f.readline())
            (work / "tail.fa").write_bytes(f.read())
        samples = ["ref.fa", "tail.fa"]
        lengths = list(map(len, rows))
    else:
        lengths = []
        with src.open("wb") as out:
            for i, (file, data) in enumerate(assemblies(folder, name)):
                sample = f"sample{i:02}.fa"
                samples.append(sample)
                with (work / sample).open("wb") as part:
                    for record in data.split(b">")[1:]:
                        seq = b"".join(record.splitlines()[1:])
                        if not seq or seq.translate(None, b"ACGTN"):
                            raise ValueError(file)
                        part.write(f">S{len(lengths)}\n".encode())
                        part.write(seq)
                        part.write(b"\n")
                        lengths.append(len(seq))
                with (work / sample).open("rb") as part:
                    shutil.copyfileobj(part, out)
    (work / "files").write_text("in.fa\n")
    return samples, dict(fasta_sha256=sha(src), input_bytes=src.stat().st_size,
                         records=len(lengths), bases=sum(lengths), longest=max(lengths))


def commands(tool, samples):
    if tool.startswith("agc"):
        mode = "-c " if samples[0] == "ref.fa" else ""
        options = "-s 150000 -b 128 " if tool == "agc-large" else ""
        return (f"agc create -t 1 {mode}{options}-o a.agc " + " ".join(samples),
                "a.agc", "agc getcol -t 1 -l 100000000 a.agc", None)
    if tool.startswith("gnc"):
        return (f"{tool} cf --max -t 1 -I files a.gnc", "a.gnc",
                f"{tool} df a.gnc dest", "dest/in.fa")
    return METHODS[tool]


def measure(work, tool, samples, digest):
    encode, archive, decode, output = commands(tool, samples)
    enc = timed(work, encode)
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        dst = Path(tmp)
        f = (work / archive).rename(dst / archive)
        dec = timed(dst, decode, None if output else "out.fa")
        restored = sha(dst / (output or "out.fa"))
        if restored != digest:
            raise ValueError(f"{tool} did not restore {digest}")
        return dict(tool=tool, bytes=f.stat().st_size, sha256=sha(f), restored=restored,
                    encode=enc, decode=dec, commands=[encode, decode])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tools", nargs="+", required=True)
    parser.add_argument("--inputs", nargs="+", default=["plant", "yeast", "toad"])
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    binaries = {"measure_process"}
    for tool in args.tools:
        enc, _, dec, _ = commands(tool, ["sample00.fa"])
        binaries.update([enc.split()[0], dec.split()[0]])
    report = dict(platform=platform.platform(), driver=sha(__file__),
                  binaries={k: sha(shutil.which(k)) for k in sorted(binaries)}, results={})
    for name in args.inputs:
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            samples, info = prepare(args.folder, name, work)
            print(name, info, flush=True)
            report["results"][name] = info
            info["trials"] = []
            for rep in range(args.repeat):
                for tool in (args.tools if rep % 2 == 0 else reversed(args.tools)):
                    print("Starting", name, tool, flush=True)
                    r = measure(work, tool, samples, info["fasta_sha256"])
                    print(name, tool, r["bytes"], r["encode"], r["decode"], flush=True)
                    info["trials"].append(r)
                    args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
