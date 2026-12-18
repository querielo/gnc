"""Perturb two independent heuristics in temporary builds. Never select a winner."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from benchmark_attack import sha, writefa
from benchmark_ranges import CASES, fixture
from benchmark_specialists import timed
from cohorts import datasets

ROOT = Path(__file__).resolve().parents[2]
LEVELS = ("half", "default", "double")


def compile_variant(work, name, threshold, weight):
    tree = work / name
    for folder in ("src", "include", "packaging"):
        shutil.copytree(ROOT / folder, tree / folder)
    shutil.copy(ROOT / "CMakeLists.txt", tree)
    for file, before, value in (("parse", "opt.interval_index ? 64 :", threshold),
                                ("sketch", "4 * std::bit_width(2 * d)", weight)):
        path = tree / "src" / (file + ".inc")
        text = path.read_text()
        if text.count(before) != 1:
            raise ValueError(f"{file} heuristic changed")
        after = before.replace("64" if file == "parse" else "4", str(value))
        path.write_text(text.replace(before, after))
    subprocess.run(["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release",
                    "-DGNC_NATIVE_OPT=OFF"], cwd=tree, check=True)
    subprocess.run(["cmake", "--build", "build", "--target", "gnc"], cwd=tree, check=True)
    return tree / "build/gnc"


def sizes(work, binaries, data, name):
    _, info = fixture(data, name, work)
    result = {"input": info["fasta_sha256"], "bytes": {}}
    for level, exe in binaries.items():
        archive = level + ".gnc"
        subprocess.run([exe, "pack", "--index", "in.fa", archive], cwd=work, check=True)
        subprocess.run([exe, "unpack", archive, level], cwd=work, check=True)
        if sha(work / level / "in.fa") != result["input"]:
            raise ValueError(f"{name} recovery")
        result["bytes"][level] = (work / archive).stat().st_size
    return result


def sketches(work, binaries, rows):
    writefa(work / "in.fa", rows)
    subprocess.run([binaries["default"], "c", "-t", "1", "--max", "--aligned", "in.fa", "rows.gnc"],
                   cwd=work, check=True)
    result = {"input": sha(work / "in.fa"), "trials": []}
    for order in itertools.permutations(LEVELS):
        for level in order:
            sha(work / "rows.gnc")
            command = f"{binaries[level]} sketch --zero-decode rows.gnc -k 21 -s 1000"
            cost = timed(work, command, "result")
            doc = json.loads((work / "result").read_bytes())
            dig = hashlib.sha256(json.dumps(doc["sketches"]).encode()).hexdigest()
            if not doc["zero_sequence_decode"] or dig != result.setdefault("hash", dig):
                raise ValueError("sketch disagreement")
            result["trials"].append([level, *cost, doc["sketch_strategy"]])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--coordinates", action="store_true", help="run the labelled test separately")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        binaries = {name: compile_variant(work, name, threshold, weight)
                    for name, threshold, weight in zip(LEVELS, (32, 64, 128), (2, 4, 8))}
        if args.coordinates:
            from benchmark_mapping_truth import run
            labelled = {}
            for level, exe in binaries.items():
                target = work / "labels" / level
                run(exe, target, "indexed")
                labelled[level] = json.loads((target / "indexed_truth.json").read_bytes())
            args.output.write_text(json.dumps(labelled, indent=2) + "\n")
            return
        report = dict(binaries={k: sha(v) for k, v in binaries.items()}, sizes={}, panels={})
        for name, rows, _ in datasets(args.data, (7000000, 8000000, 9000000)):
            if name.startswith("fly-"):
                report["panels"][name] = sketches(work, binaries, rows)
                print(name, flush=True)
                args.output.write_text(json.dumps(report, indent=2) + "\n")
        for name in CASES:
            with tempfile.TemporaryDirectory(dir=tmp) as sub:
                report["sizes"][name] = sizes(Path(sub), binaries, args.data, name)
            print(name, report["sizes"][name]["bytes"], flush=True)
            args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
