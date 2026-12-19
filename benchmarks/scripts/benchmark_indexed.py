#!/usr/bin/env python3
"""Paired Linux file-cache benchmark. Run from a built tree (see INDEXED.md)."""
import argparse
import contextlib
import ctypes
import gzip
import hashlib
import itertools
import json
import mmap
import os
import platform
import random
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

from benchmark_attack import panel, sha, writefa

REFERENCE = "7538d736aa80168448819c75faf299abe6672061fa38a4606fec8ca4f575c35d"
TOOLS = ("gnc", "indexed_sketch", "decoded_oracle", "measure_process")


def datasets(path):
    if sha(path) != REFERENCE:
        raise ValueError("Expected the pinned UCSC sacCer3 chromFa.tar.gz")
    with tarfile.open(path) as archive:
        rows = []
        for member in sorted(archive.getmembers(), key=lambda x: x.name):
            if member.isfile() and member.name.endswith(".fa"):
                header, *body = archive.extractfile(member).read().splitlines()
                if not header.startswith(b">") or any(b">" in line for line in body):
                    raise ValueError(member.name)
                rows.append(b"".join(body).upper().decode("ascii"))
        yield "yeast", rows
    # Match the sparse, mixed and dense fixtures of the original in-memory control.
    yield "sparse", panel(919100, 120000, 32, .0002)
    yield "mixed", panel(919103, 120000, 32, .0002, True)
    yield "dense", panel(919102, 120000, 16, .05)
    # Additional roots are paired across profiles. No parameter tuning.
    for seed in range(74001, 74006):
        yield f"sparse-{seed}", panel(seed, 120000, 32, .0002)
        yield f"mixed-{seed}", panel(seed, 120000, 32, .0002, True)
        yield f"dense-{seed}", panel(seed, 120000, 16, .05)


def prepare(paths, cold):
    """Only alter temporary data files. Verify guest residency before every run."""
    libc = ctypes.CDLL(None, use_errno=True)
    for path in paths:
        with path.open("rb") as f:
            if cold:
                os.fsync(f.fileno())
                os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
            else:
                f.read()
            with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_COPY) as view:
                pages = (len(view) + mmap.PAGESIZE - 1) // mmap.PAGESIZE
                flags = (ctypes.c_ubyte * pages)()
                address = ctypes.addressof(ctypes.c_char.from_buffer(view))
                if libc.mincore(ctypes.c_void_p(address), ctypes.c_size_t(len(view)), flags):
                    raise OSError(ctypes.get_errno(), "mincore")
                if any((v & 1) == cold for v in flags):
                    raise RuntimeError(f"Unverified cache state for {path.name}, cold={cold}")


def measure(cmd, expected=None):
    output = subprocess.check_output(["./measure_process", "timing", *cmd])
    if expected is not None and output != expected:
        raise ValueError(f"Output mismatch for {cmd}")
    ms, kib = Path("timing").read_text().split()
    return [round(float(ms), 4), int(kib)]


def order(methods, rep):
    # Even-sized balanced Latin square. Each method follows every other once per cycle.
    keys = list(methods)
    n = len(keys)
    if n == 3:
        return list(itertools.permutations(keys))[rep % 6]  # original three paths
    return [keys[(rep + (-(i + 1) // 2 if i % 2 else i // 2)) % n] for i in range(n)]


def run(name, rows, repeats, controls=False):
    src, arc, bgz = map(Path, ("input.fa", "rows.gnc", "rows.fa.gz"))
    writefa(src, rows)
    files = {"gnc": [arc], "bgzf": [bgz, Path(str(bgz)+".fai"), Path(str(bgz)+".gzi")]}
    builds = {
        "gnc": [["./gnc", "c", "-t", "1", "--max", "--index",
                 "--no-panel" if name == "yeast" else "--aligned", src, arc]],
        "bgzf": [["./bgzip", "-@", "1", "-i", "-o", bgz, src], ["./samtools", "faidx", bgz]],
    }
    if controls:
        for method in ("zstd", "xor"):
            path = Path(method + ".bin")
            files[method] = [path]
            mode = "pack" if method == "zstd" else "pack-xor"
            builds[method] = [["./indexed_sketch", mode, src, path]]
    result = dict(bases=sum(map(len, rows)), records=len(rows), fasta_sha256=sha(src),
                  builds=[], storage={}, trials=[])
    for rep in range(4):
        for method in order(builds, rep):
            for path in files[method]:
                path.unlink(missing_ok=True)
            prepare([src], False)
            times = [measure(cmd) for cmd in builds[method]]
            result["builds"].append([method, *times])
            storage = {f.name: [f.stat().st_size, sha(f)] for f in files[method]}
            if result["storage"].setdefault(method, storage) != storage:
                raise ValueError("Non-deterministic archive or index")
    if gzip.decompress(bgz.read_bytes()) != src.read_bytes():
        raise ValueError("BGZF round trip failed")
    subprocess.run(["./gnc", "d", arc, "decoded.fa"], check=True)
    decoded = ["".join(record.splitlines()[1:]) for record in Path("decoded.fa").read_text().split(">")[1:]]
    if decoded != rows:
        raise ValueError("GNC round trip failed")
    subprocess.run(["./decoded_oracle", "sketch", src, "expected", "21", "1000"], check=True)
    hashes = Path("expected").read_bytes()
    result["sketch_sha256"] = hashlib.sha256(hashes).hexdigest()
    sketch = {"gnc": ["./indexed_sketch", "gnc", arc],
              "bgzf": ["./indexed_sketch", "bgzf", bgz]}
    if name != "yeast":
        sketch["decoded"] = ["./indexed_sketch", "decoded", arc]
        files["decoded"] = [arc]
    if controls:
        files["partition"] = [arc]
        sketch["partition"] = ["./indexed_sketch", "partition", arc]
        for method in ("zstd", "xor"):
            path = files[method][0]
            if subprocess.check_output(["./indexed_sketch", "read-" + method, path]) != "".join(rows).encode():
                raise ValueError(f"{method} round trip failed")
            sketch[method] = ["./indexed_sketch", method, path]
    rng = random.Random(3781)
    for rep in range(repeats):
        i = rng.randrange(len(rows))
        start = rng.randrange(len(rows[i]) - 1024 + 1)
        region = f"S{i}:{start+1}-{start+1024}"
        seq = rows[i][start:start+1024]
        expected = (f">{region}\n" + "".join(seq[j:j+60]+"\n" for j in range(0, len(seq), 60))).encode()
        access = {"gnc": ["./gnc", "faidx", arc, region],
                  "bgzf": ["./samtools", "faidx", "-n", "60", bgz, region]}
        for task, commands in (("range", access), ("sketch", sketch)):
            for cold in (True, False) if rep % 2 == 0 else (False, True):
                pair = {}
                for method in order(commands, rep):
                    prepare(files[method], cold)
                    target = expected if task == "range" else hashes
                    pair[method] = measure(commands[method], target)
                result["trials"].append([region if task == "range" else task,
                                         "cold" if cold else "warm", pair])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cohorts", action="store_true", help="reference is the directory of five pinned files")
    parser.add_argument("--repeats", type=int, default=12)
    args = parser.parse_args()
    if args.repeats < 6 or args.repeats % 6:
        parser.error("Use a multiple of six to balance execution order")
    tools = {name: Path(name).resolve() for name in TOOLS}
    for name in ("samtools", "bgzip"):
        tools[name] = Path(shutil.which(name))
    record = dict(platform=platform.platform(), python=platform.python_version(),
                  cpu=next(line.split(":")[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                           if line.startswith("model name")),
                  samtools=subprocess.check_output(["samtools", "--version"], encoding="utf-8",
                                                   errors="replace").splitlines()[:2],
                  binaries={name: sha(path) for name, path in tools.items()},
                  source=sha("src/gnc.cpp"), driver=sha(__file__), reference=REFERENCE, results={})
    if args.cohorts:
        import cohorts
        record["reference"] = cohorts.SOURCES
        record["controls"] = {p.name: sha(p) for p in Path(__file__).parent.iterdir()
                              if p.name in ("cohorts.py", "indexed_sketch.cpp", "cohort_controls.hpp")}
        inputs = cohorts.benchmark_inputs(args.reference)
    else:
        inputs = ((name, rows, {}) for name, rows in datasets(args.reference))
    for name, rows, metadata in inputs:
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            for tool, path in tools.items():
                shutil.copy2(path, Path(tmp)/tool)
            with contextlib.chdir(tmp):
                record["results"][name] = run(name, rows, args.repeats, args.cohorts) | metadata
        args.output.write_text(json.dumps(record, separators=(",", ":"))+"\n")
        print(name, "verified", flush=True)


if __name__ == "__main__":
    main()
