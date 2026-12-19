"""Benchmark native interval access using existing real FASTA fixtures."""
import argparse
import json
import platform
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

from benchmark_large import prepare
from benchmark_specialists import sha, timed

ROOT = Path(__file__).resolve().parents[2]


def batches(work):
    rng = random.Random(731)
    fai = [line.split("\t")[:2] for line in (work / "in.fa.fai").read_text().splitlines()]
    for count, width in ((32, 50), (1000, 500)):
        requests = []
        for _ in range(count):
            record, length = rng.choice(fai)
            n = int(length)
            lo = rng.randint(0, max(0, n - width))
            requests.append((record, lo, min(n, lo + width)))
        (work / "regions").write_text("".join(f"{r}:{l+1}-{h}\n" for r, l, h in requests))
        (work / "bed").write_text("".join(f"{r}\t{l}\t{h}\tx\t0\t{'+-'[i%2]}\n"
                                         for i, (r, l, h) in enumerate(requests)))
        yield f"{count}x{width}"


def measure(work, name, args):
    _, info = prepare(args.small if name == "toad" else args.large, name, work)
    setup = info["setup"] = {}
    for output, command in (
        ("in.fa.fai", "samtools faidx in.fa"),
        ("plain.gnc", "gnc pack in.fa plain.gnc"),
        ("indexed.gnc", "gnc pack --index in.fa indexed.gnc"),
    ):
        setup[output] = [*timed(work, command), (work / output).stat().st_size]
    for archive in ("plain.gnc", "indexed.gnc"):
        restored = work / (archive + ".restored")
        subprocess.run(["gnc", "unpack", archive, restored.name], cwd=work, check=True)
        if sha(restored / "in.fa") != info["fasta_sha256"]:
            raise ValueError(f"{name} {archive} recovery failed")

    trials = info["trials"] = {}
    for batch in batches(work):
        case = trials[batch] = {}
        for op, reference, direct in (
            ("faidx", "samtools faidx -n 60 in.fa -r regions", "gnc faidx --zero-decode ARCHIVE -r regions"),
            ("bed", "bedtools getfasta -fi in.fa -bed bed -s", "gnc bed --by-name --zero-decode ARCHIVE bed"),
        ):
            commands = {
                "baseline": reference,
                "plain": direct.replace("ARCHIVE", "plain.gnc"),
                "indexed": direct.replace("ARCHIVE", "indexed.gnc"),
            }
            order = list(commands)
            results = case[op] = {tool: [] for tool in order}
            expected = None
            for turn in range(7):
                for tool in order:
                    result = timed(work, commands[tool], "answer")
                    digest = sha(work / "answer")
                    if expected and digest != expected:
                        raise ValueError((name, commands[tool], digest, expected))
                    expected = digest
                    if turn:
                        results[tool].append([*result, digest])
                order.append(order.pop(0))
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("small", "large", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    report = dict(platform=platform.platform(), sources={p.relative_to(ROOT).as_posix(): sha(p) for p in
                  sorted([*ROOT.glob("src/*"), ROOT / "CMakeLists.txt", Path(__file__).resolve()])},
                  binaries={tool: sha(Path(shutil.which(tool))) for tool in
                            ("gnc", "samtools", "bedtools", "measure_process")}, results={})
    for name in ("toad", "plant", "yeast"):
        print(name, flush=True)
        with tempfile.TemporaryDirectory() as folder:
            report["results"][name] = measure(Path(folder), name, args)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
