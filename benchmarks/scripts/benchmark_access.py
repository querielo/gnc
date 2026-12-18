"""Warm-cache CLI comparisons and open-reader timings, with identical requests."""
import argparse
import json
import platform
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pysam
from benchmark_large import prepare
from benchmark_specialists import sha, timed

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
import pygnc


def measure(work, name, args):
    _, info = prepare(args.small if name == "toad" else args.large, name, work)
    setup = info["setup"] = {}
    for output, command in [
        ("in.fa.fai", "samtools faidx in.fa"),
        ("in.gnc", "gnc pack in.fa in.gnc"),
        ("in.2bit", "gnc twobit --zero-decode in.gnc in.2bit"),
    ]:
        setup[output] = [*timed(work, command), (work / output).stat().st_size]
    readers = {}
    info["open_ms"] = {}
    for tool, init in [("pysam", lambda: pysam.FastaFile(str(work / "in.fa"))),
                       ("gnc", lambda: pygnc.Reader(work / "in.gnc", lib_path=args.lib))]:
        start = time.perf_counter()
        readers[tool] = init()
        info["open_ms"][tool] = (time.perf_counter() - start) * 1000
    ref = readers["pysam"]
    rng = random.Random(731)
    trials = info["trials"] = {}
    for count, width in [(32, 50), (1000, 500)]:
        requests = []
        for _ in range(count):
            i = rng.randrange(ref.nreferences)
            n = ref.lengths[i]
            lo = rng.randint(0, max(0, n - width))
            requests.append((ref.references[i], lo, min(n, lo + width)))
        (work / "regions").write_text("".join(f"{r}:{l+1}-{h}\n" for r, l, h in requests))
        (work / "bed").write_text("".join(f"{r}\t{l}\t{h}\tx\t0\t{'+-'[i%2]}\n"
                                         for i, (r, l, h) in enumerate(requests)))
        case = trials[f"{count}x{width}"] = {}
        for op, baseline, direct in [
            ("faidx", "samtools faidx -n 60 in.fa -r regions", "gnc faidx --zero-decode in.gnc -r regions"),
            ("bed", "bedtools getfasta -fi in.fa -bed bed -s", "gnc bed --by-name --zero-decode in.gnc bed"),
        ]:
            commands = [baseline, direct, direct.replace("in.gnc", "--twobit in.2bit")]
            results = case[op] = {cmd: [] for cmd in commands}
            expected = None
            for turn in range(7):
                for cmd in commands:
                    result = timed(work, cmd, "answer")
                    digest = sha(work / "answer")
                    if expected and digest != expected:
                        raise ValueError((name, cmd, digest, expected))
                    expected = digest
                    if turn:
                        results[cmd].append([*result, digest])
                commands.append(commands.pop(0))
        oracle = [ref.fetch(*q) for q in requests]
        rows = case["persistent_ms"] = {key: [] for key in readers}
        for turn in range(7):
            for key in list(readers)[::1 if turn % 2 else -1]:
                fetch = readers[key].fetch
                start = time.perf_counter()
                values = [fetch(*q) for q in requests]
                elapsed = (time.perf_counter() - start) * 1000
                if values != oracle:
                    raise ValueError(key)
                if turn:
                    rows[key].append(elapsed)
    for reader in readers.values():
        reader.close()
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for arg in ("small", "large", "lib", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    report = dict(sources={str(p.relative_to(ROOT)): sha(p) for p in sorted([
                      *ROOT.glob("src/*"), Path(__file__).resolve(), ROOT / "python/pygnc/__init__.py"])},
                  platform=platform.platform(), pysam=pysam.__version__, lib=sha(args.lib),
                  binaries={tool: sha(Path(shutil.which(tool))) for tool in
                            ("gnc", "samtools", "bedtools", "measure_process")}, results={})
    for name in ("toad", "plant", "yeast"):
        print(name, flush=True)
        with tempfile.TemporaryDirectory() as folder:
            report["results"][name] = measure(Path(folder), name, args)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
