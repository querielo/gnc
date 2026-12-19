#!/usr/bin/env python3
"""Compare frozen native encoders and specialist codecs on independent studies."""
import argparse
import json
import platform
import shutil
import tempfile
from pathlib import Path
from zipfile import ZipFile

from benchmark_specialists import METHODS, order, sha, timed, trial, writefa
from cohorts import benchmark_inputs, datasets

# Zenodo record, filename and SHA-256, in evaluation order.
FILES = {
    "medicago": (7430712, "Medicago_truncatula_Dryad.zip",
                 "3e4ecc97116af901e0b5d9d8088891bf484921f9be59260737769ce49750aac0"),
    "manta": (7312296, "Mobula-alfredi_mitogenome_34haplotypes_allsites_min4x.fasta",
              "f0a658a63866546ab05005defb3c6c688ac0892809cb2abe61e1a0235ec87e91"),
    "toad-mt": (14044209, "Duttaphrynus_mitogenomes.fas",
                "bbbed15b9ed348deb17e859cf7f0b3bca67134bb87e879b7ec08502afea85aee"),
    "toad-rad": (14044209, "Duttaphrynus_cf_melanostictus_East_n52p52_628kb.fas",
                 "57a81f9d680290b559318c22c6bcbae0e5f232f2628d8e1eeaa15150c5b7a341"),
}
SPECIALISTS = ["agc", "agc-large", "mbgc-1", "mbgc-3", "naf-1", "naf-22"]
SCRIPTS = Path(__file__).resolve().parent


def independent(folder):
    # A common alphabet and layout for all four codecs. Retain lengths,
    # including the unequal ray records. No reference fill or realignment.
    symbols = bytes(b if b in b"ACGTN" else ord("N") for b in range(256))
    for name, (_, filename, digest) in FILES.items():
        path = folder / filename
        if sha(path) != digest:
            raise ValueError(filename)
        if name == "medicago":
            with ZipFile(path) as archive:
                data = archive.read("Sequence alignments/Phylogenomic analysis/Concatenated sequences.nex")
            matrix = data.split(b"matrix\n")[1].split(b";")[0]
            rows = [line.split()[-1] for line in matrix.splitlines() if line.strip()]
        else:
            data = path.read_bytes()
            yield name + "-original", data, None
            rows = [b"".join(r.splitlines()[1:]) for r in data.split(b">")[1:]]
        normalized = [row.upper().translate(symbols).decode("ascii") for row in rows]
        changed = sum(len(row.upper().translate(None, b"ACGTN")) for row in rows)
        yield name, normalized, dict(rows=len(rows), min_length=min(map(len, rows)),
                                     max_length=max(map(len, rows)), masked=changed)


def published(folder):
    for name, rows, _ in benchmark_inputs(folder):
        yield name, rows, None
    for name, rows, _ in datasets(folder, (4000000, 5000000, 6000000)):
        if name.startswith("fly-"):
            yield name, rows, None


def native_trial(work, tool, digest):
    command = METHODS["native"][0].replace("gnc ", tool + " ", 1)
    enc = timed(work, command)
    with tempfile.TemporaryDirectory(dir=work) as folder:
        dst = Path(folder)
        archive = (work / "a.gnc").rename(dst / "a.gnc")
        dec = timed(dst, f"{tool} df a.gnc dest")
        restored = sha(dst / "dest/in.fa")
        if restored != digest:
            raise ValueError(f"{tool} changed the file")
        return dict(method=tool, bytes=archive.stat().st_size, sha256=sha(archive),
                    restored=restored, encode=enc, decode=dec)


def measure(work, data, info, index, prior):
    src = work / "in.fa"
    if isinstance(data, bytes):
        src.write_bytes(data)
    else:
        writefa(src, data)
    digest = sha(src)
    if prior and digest != prior["fasta_sha256"]:
        raise ValueError("Published input changed")
    (work / "files").write_text("in.fa\n")
    if info:
        with src.open("rb") as f:
            (work / "ref.fa").write_bytes(f.readline() + f.readline())
            (work / "tail.fa").write_bytes(f.read())
    runs = []
    for rep in range(6):
        for tool in order(["gnc-prior", "gnc"], rep + index):
            runs.append(native_trial(work, tool, digest))
        if info and rep % 2 == 0:
            for method in order(SPECIALISTS, 3 * index + rep // 2):
                runs.append(trial(work, method, data, digest))
    hashes = {r["sha256"] for r in runs if r["method"] in ("gnc", "gnc-prior")}
    if prior:
        hashes.update(t["sha256"] for t in prior["trials"] if t["method"] == "native")
    if len(hashes) != 1:
        raise ValueError("Archive bytes changed")
    return dict(fasta_sha256=digest, input_bytes=src.stat().st_size, panel=info, trials=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("published", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prior = json.loads((SCRIPTS.parent / "specialists.json").read_text())
    previous = prior["results"] | json.loads((SCRIPTS.parent / "windows.json").read_text())["results"]
    tools = "gnc gnc-prior measure_process agc mbgc ennaf unnaf".split()
    report = dict(platform=platform.platform(), files=FILES, previous=prior["source"],
                  source=sha(SCRIPTS.parents[1] / "src/gnc.cpp"),
                  scripts={s: sha(SCRIPTS / s) for s in ("benchmark_independent.py",
                           "benchmark_specialists.py", "cohorts.py", "benchmark_indexed.py")},
                  binaries={tool: sha(shutil.which(tool)) for tool in tools},
                  methods={m: METHODS[m] for m in ["native", *SPECIALISTS]}, results={})
    for group in (independent(args.inputs), published(args.published)):
        for name, data, info in group:
            with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
                result = measure(Path(tmp), data, info, len(report["results"]), previous.get(name))
            report["results"][name] = result
            print(name, [(t["method"], t["bytes"]) for t in result["trials"][:8]], flush=True)
            args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
