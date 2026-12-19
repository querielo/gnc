"""Matched interval trials with guest page-cache checks on disk-backed Linux storage."""
import argparse
from itertools import permutations
import json
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

from benchmark_indexed import order, prepare as set_cache
from benchmark_large import commands, sha, timed
from benchmark_native_access import ROOT, batches
from benchmark_stream import extension_bytes
from range_inputs import fixture

FILES = {"FASTA": ["in.fa", "in.fa.fai"], "BGZF": ["in.fa.gz", "in.fa.gz.fai", "in.fa.gz.gzi"],
         "AGC": ["a.agc"], "AGC-p": ["a.agc"], "Old": ["old.gnc"], "GNC": ["block.gnc"]}
CASES = ("toad", "fly", "nematode", "plant", "yeast", "worm")


def build_one(work, command, file):
    return [command, *timed(work, command), (work / file).stat().st_size, sha(work / file)]


def build(work, info):
    info["GNC"] = build_one(work, "gnc pack --index in.fa block.gnc", "block.gnc")
    info["BGZF"] = [timed(work, "bgzip -c in.fa", "in.fa.gz"), timed(work, "samtools faidx in.fa.gz")]
    info["bytes"] = {f: (work / f).stat().st_size for paths in FILES.values() for f in paths}
    info["index_bytes"] = {k: extension_bytes(work / FILES[k][0]) for k in ("Old", "GNC")}
    recovered = info["recovered"] = {}
    for method in ("GNC", "Old"):
        archive = FILES[method][0]
        subprocess.run(["gnc", "unpack", archive, method], cwd=work, check=True)
        recovered[method] = sha(work / method / "in.fa")
    timed(work, "bgzip -dc in.fa.gz", "restored.fa")
    recovered["BGZF"] = sha(work / "restored.fa")
    recovered["AGC"] = sha(work / "agc.fa")
    if set(recovered.values()) != {info["fasta_sha256"]}:
        raise ValueError("archive recovery mismatch")


def queries(work, info, agc_threads=12):
    trials = info["trials"] = {}
    for batch in batches(work):
        regions = (work / "regions").read_text().splitlines()
        # faidx regions are one-based inclusive. AGC uses zero-based inclusive endpoints.
        agc = []
        for region in regions:
            name, coords = region.split(":")
            start, end = map(int, coords.split("-"))
            agc.append(f"{name}:{start - 1}-{end - 1}")
        commands = {"FASTA": "samtools faidx -n 60 in.fa -r regions",
                    "BGZF": "samtools faidx -n 60 in.fa.gz -r regions",
                    "Old": "gnc-prior faidx --zero-decode old.gnc -r regions",
                    "GNC": "gnc faidx --zero-decode block.gnc -r regions",
                    "AGC": f"agc getctg -t {agc_threads} -l 60 a.agc " + " ".join(agc),
                    "AGC-p": f"agc getctg -t {agc_threads} -l 60 -p a.agc " + " ".join(agc)}
        timed(work, commands["FASTA"], "gold")
        gold = (work / "gold").read_bytes()
        expected = [b"".join(row.splitlines()[1:]) for row in gold.split(b">")[1:]]
        if len(expected) != len(regions):
            raise ValueError("missing faidx output")
        case = trials[batch] = dict(regions=sha(work / "regions"), gold=sha(work / "gold"),
                                   bases=sum(map(len, expected)), warm=[], cold=[])
        for turn in range(len(FILES)):
            for state in (("warm", "cold") if turn % 2 == 0 else ("cold", "warm")):
                for method in order(FILES, turn):
                    set_cache([work / f for f in FILES[method]], state == "cold")
                    metrics = timed(work, commands[method], "out")
                    answer = (work / "out").read_bytes()
                    if method.startswith("AGC"):
                        rows = answer.split(b">")[1:]
                        if [b"".join(row.splitlines()[1:]) for row in rows] != expected:
                            raise ValueError((method, batch, "ordered bases"))
                    elif answer != gold:
                        raise ValueError((method, batch, "FASTA bytes"))
                    case[state].append([method, *metrics, sha(work / "out")])
    info["sketch"] = []
    methods = {"Old": ("gnc-prior", "old.gnc"), "Core": ("gnc-prior", "block.gnc"),
               "GNC": ("gnc", "block.gnc")}
    for sequence in permutations(methods):
        for method in sequence:
            exe, arc = methods[method]
            set_cache([work / arc], False)
            cost = timed(work, f"{exe} sketch --zero-decode {arc} -k 21 -s 1000", "sketch")
            result = json.loads((work / "sketch").read_bytes())
            if not result["zero_sequence_decode"] or len(result["sketches"]) != info["records"]:
                raise ValueError("unexpected sketch path")
            digest = sha(work / "sketch")
            if info["sketch"] and digest != info["sketch"][0][-1]:
                raise ValueError("sketch disagreement")
            info["sketch"].append([method, *cost, digest])
    return info


def manifest():
    scripts = Path(__file__).resolve().parent
    sources = [*ROOT.glob("src/*"), ROOT / "CMakeLists.txt", Path(__file__).resolve(),
               *(scripts / name for name in ("range_inputs.py", "benchmark_indexed.py",
                                             "benchmark_native_access.py", "benchmark_large.py",
                                             "benchmark_stream.py", "benchmark_specialists.py"))]
    cpu = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith("model name"))
    return dict(cpu=cpu, platform=platform.platform(),
                sources={p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(sources)},
                binaries={tool: sha(shutil.which(tool)) for tool in
                          ("gnc", "gnc-prior", "agc", "samtools", "bgzip", "measure_process")}, results={})


def prepare(work, folder, name):
    samples, info = fixture(folder, name, work)
    enc, _, dec, _ = commands("agc", samples)
    info["FASTA"] = build_one(work, "samtools faidx in.fa", "in.fa.fai")
    info["Old"] = build_one(work, "gnc-prior pack --index in.fa old.gnc", "old.gnc")
    info["AGC"] = build_one(work, enc, "a.agc")
    timed(work, dec, "agc.fa")
    build(work, info)
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    args = parser.parse_args()
    report = manifest()
    for name in args.cases:
        print(name, flush=True)
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            data = prepare(work, args.folder, name)
            report["results"][name] = queries(work, data)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
