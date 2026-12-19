"""Compare three sketch readers and verify direct tables on identical archives."""
import argparse
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile

from benchmark_attack import sha
from benchmark_large import assemblies

ROOT = Path(__file__).resolve().parents[2]
FILES = {
    "ddCocGroe1.1.hap1.fa.gz": "00a25cdafa2a874051e2871beb7e2faabfabfc022648304209ea66235a6fdd13",
    "ddCocGroe1.1.hap2.fa.gz": "3485eb5bf8cf6adf05681df16c0a996a968439a30756bfbbfe0c894d00d30571",
    "ScRAPdb_20240610_mitochondrial_genome.tar.gz":
        "7cf4b50131c9124077aaff98659aad9b978e8b6c9f3fc50c7211fb791f6ed4b7",
}

def raw_files(name, external, fresh):
    if name in ("plant", "yeast"):
        for _, data in assemblies(external, name):
            yield data
        return
    for filename, digest in FILES.items():
        path = fresh / filename
        if filename.endswith(".tar.gz") != (name == "scrap"):
            continue
        if sha(path) != digest:
            raise ValueError(filename)
        if name == "scrap":
            with tarfile.open(path) as tar:
                members = [m for m in tar if m.isfile() and m.name.endswith(".mitochondrial_genome.tidy.fa.gz")]
                for member in sorted(members, key=lambda m: m.name):
                    yield gzip.decompress(tar.extractfile(member).read())
        else:
            with gzip.open(path) as f:
                yield f.read()


def timed(work, args):
    data = subprocess.check_output(["./measure", "log", *args], cwd=work)
    ms, rss = (work / "log").read_text().split()
    return data, [float(ms), int(rss)]


def extension_bytes(archive):
    with archive.open("rb") as f:
        def vint():
            x = 0
            for shift in range(0, 64, 7):
                b = f.read(1)[0]
                x |= (b & 127) << shift
                if b < 128:
                    return x
            raise ValueError("invalid length")
        if f.read(5) != b"GNC\0\x10":
            raise ValueError("unexpected container")
        f.read(2)
        vint()
        vint()
        return vint()


CHECKS = ((17, 1501), (45, 127))

sys.path.insert(0, str(ROOT / "tests"))
from test_stream import check_tables

TOOLS = ("full", "prior", "direct")
CASES = ("plant", "scurvygrass", "yeast", "scrap", "worm", "spurge")
FRESH = {
    "worm": ("Worm_PB.tar.gz", "95fc89b2e60950d3416a56178b79f2390f39ce7088dd4f9175a86bc441360c45"),
    "spurge": ("Euphorbia_jolkinii_plastome.fas", "53a37425be99720921e86d933d88863dea73633a7c7099897a10851312e01a3e"),
}


def inputs(name, external, fresh, new):
    if name not in FRESH:
        yield from raw_files(name, external, fresh)
        return
    filename, digest = FRESH[name]
    path = new / filename
    if sha(path) != digest:
        raise ValueError(filename)
    if name == "worm":
        with tarfile.open(path) as tar:
            for file in ("Canu.fasta", "FALCON.fa", "Flye.fa", "MaSuRCA.fasta"):
                yield tar.extractfile("Worm_PB/" + file).read()
    else:
        yield path.read_bytes()


def records(path):
    with path.open("rb") as f:
        for header in f:
            yield header[1:].strip().decode(), next(f).strip()


def prepare(w, name, external, fresh, new, prior):
    src, arc = w / "in.fa", w / "rows.gnc"
    count = bases = 0
    with src.open("wb") as out:
        for fasta in inputs(name, external, fresh, new):
            for part in fasta.split(b">")[1:]:
                row = b"".join(part.splitlines()[1:]).upper()
                if name == "spurge":
                    row = row.replace(b"-", b"")
                if not row:
                    raise ValueError("empty record")
                out.write(f">S{count}\n".encode() + row + b"\n")
                count += 1
                bases += len(row)
    data = dict(input=sha(src), records=count, bases=bases, trials=[], checks={})
    cached = w / (name + ".gnc")
    if name in prior and cached.is_file() and sha(cached) == prior[name]["archive"]:
        shutil.copyfile(cached, arc)
    else:
        subprocess.run(["./direct", "pack", src.name, arc.name], cwd=w, check=True)
    data.update(archive=sha(arc), bytes=arc.stat().st_size)
    if extension_bytes(arc) or (name in prior and any(data[k] != prior[name][k]
            for k in ("input", "records", "bases"))):
        raise ValueError("unexpected extension or changed data")
    with tempfile.TemporaryDirectory(dir=w) as dest:
        subprocess.run(["./direct", "unpack", arc.name, dest], cwd=w, check=True)
        if sha(Path(dest) / src.name) != data["input"]:
            raise ValueError("changed input bytes")
    data["gaps"] = check_tables(w / "direct", arc, records(src))
    return data


def trial(w, data, tool, k, s):
    if sha(w / "rows.gnc") != data["archive"]:
        raise ValueError("archive changed")
    cmd = ["./" + tool, "sketch", "rows.gnc", "-k", str(k), "-s", str(s)]
    direct = tool != "full"
    if direct:
        cmd.append("--zero-decode")
    raw, cost = timed(w, cmd)
    doc = json.loads(raw)
    if (doc["sketch_strategy"] != ("packed_scan" if direct else "full_decode")
            or doc["zero_sequence_decode"] != direct or len(doc["sketches"]) != data["records"]
            or (doc["k"], doc["sketch_size"]) != (k, s)):
        raise ValueError("wrong execution path or settings")
    text = "".join(" ".join(map(str, row["hashes"])) + "\n" for row in doc["sketches"])
    return [tool, *cost, sha256(text.encode()).hexdigest()]


def run(w, external, fresh, new, output):
    prev = json.loads((ROOT / "benchmarks/packed.json").read_text())["results"]
    sources = [p.relative_to(ROOT).as_posix() for p in sorted((ROOT / "src").glob("*"))]
    sources += ["tests/test_stream.py", "benchmarks/scripts/benchmark_stream.py",
                "benchmarks/scripts/full_release_control.patch", "benchmarks/scripts/measure_process.c"]
    report = dict(platform=platform.platform(), cpu=next(
        line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
        if line.startswith("model name")), sources={p: sha(ROOT / p) for p in sources},
        binaries={t: sha(w / t) for t in (*TOOLS, "measure")}, results={})
    for name in CASES:
        print("preparing", name, flush=True)
        d = report["results"][name] = prepare(w, name, external, fresh, new, prev)
        print(name, d["records"], d["bases"], d["bytes"], d["gaps"], flush=True)
        if name in prev:
            d["hashes"] = prev[name]["trials"][0][-1]
        for order in permutations(TOOLS):
            for t in order:
                row = trial(w, d, t, 21, 1000)
                if row[-1] != d.setdefault("hashes", row[-1]):
                    raise ValueError((name, t, "default sketch mismatch"))
                d["trials"].append(row)
            print(name, [(t, round(ms), rss) for t, ms, rss, _ in d["trials"][-3:]], flush=True)
        for k, s in CHECKS:
            pair = [trial(w, d, t, k, s) for t in ("direct", "full")]
            if pair[0][-1] != pair[1][-1]:
                raise ValueError((name, k, s, "sketch mismatch"))
            d["checks"][f"{k},{s}"] = pair
        output.write_text(json.dumps(report, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tools", type=Path)
    parser.add_argument("external", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        for t in (*TOOLS, "measure"):
            shutil.copy(args.tools / t, work)
        run(work, args.external, args.external, args.external, args.output)
