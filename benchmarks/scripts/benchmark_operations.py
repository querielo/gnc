"""Time native packing, restoration and direct queries against the same normalized FASTA."""
import argparse
import json
import platform
import shutil
import tempfile
from pathlib import Path

from benchmark_large import prepare, sha, timed

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ("gnc", "measure_process", "seqkit", "samtools", "bedtools")


def requests(work):
    with (work / "in.fa").open("rb") as src, (work / "ranges.bed").open("w") as bed, \
            (work / "regions").open("w") as regions, (work / "expected").open("wb") as out:
        for i, header in enumerate(src):
            name = header[1:].strip().decode()
            row = next(src).strip()
            first = (len(row) - min(50, len(row))) // 2
            end = min(first + 50, len(row))
            print(name, first, end, sep="\t", file=bed)
            print(f"{name}:{first+1}-{end}", file=regions)
            out.write(f">{name}:{first+1}-{end}\n".encode() + row[first:end] + b"\n")


def measure(work, name, info, repeats):
    digest = info["fasta_sha256"]
    requests(work)
    trials = info["trials"] = []
    for _ in range(repeats):
        enc = timed(work, "gnc pack in.fa rows.gnc")
        arc = work / "rows.gnc"
        archive = sha(arc)
        if archive != info.setdefault("archive", archive):
            raise ValueError("archive bytes changed")
        info["bytes"] = arc.stat().st_size
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            dst = Path(tmp)
            arc.rename(dst / arc.name)
            dec = timed(dst, "gnc unpack rows.gnc dest")
            restored = sha(dst / "dest/in.fa")
            if restored != digest:
                raise ValueError("native round trip failed")
            (dst / arc.name).rename(arc)
        trials.append(dict(encode=enc, decode=dec, restored=restored))
    queries = {
        "sizes": "gnc sizes rows.gnc --zero-decode",
        "seqkit": "seqkit fx2tab -j 1 -n -i -l in.fa",
        "regions": "gnc faidx rows.gnc --zero-decode -r regions",
        "samtools": "samtools faidx -n 60 in.fa -r regions",
        "bed": "gnc bed rows.gnc --zero-decode --by-name ranges.bed",
        "bedtools": "bedtools getfasta -fi in.fa -bed ranges.bed",
        "composition": "gnc composition rows.gnc --zero-decode",
        "gaps": "gnc gaps rows.gnc --zero-decode",
        "qc": "gnc qc rows.gnc --zero-decode",
        "sketch": "gnc sketch rows.gnc --zero-decode -k 21 -s 1000",
    }
    info["queries"] = queries
    info["index"] = timed(work, "samtools faidx in.fa")
    info["index_bytes"] = (work / "in.fa.fai").stat().st_size
    expected = sha(work / "expected")
    checks = info["outputs"] = {}
    for i, trial in enumerate(trials):
        for key in (queries if i % 2 == 0 else reversed(queries)):
            trial[key] = timed(work, queries[key], "answer")
            data = (work / "answer").read_bytes()
            if key in ("qc", "sketch"):
                doc = json.loads(data)
                if key == "sketch" and (not doc["zero_sequence_decode"] or len(doc["sketches"]) != info["records"]):
                    raise ValueError("wrong reader")
                continue
            if key in ("bed", "bedtools"):
                lines = data.splitlines()
                if len(lines) != 2 * info["records"]:
                    raise ValueError("missing BED output")
                if lines[1::2] != (work / "expected").read_bytes().splitlines()[1::2]:
                    raise ValueError("wrong BED sequences")
            value = sha(work / "answer")
            if value != checks.setdefault(key, value):
                raise ValueError(f"{key} changed")
        if checks["sizes"] != checks["seqkit"] or checks["regions"] != expected or checks["samtools"] != expected:
            raise ValueError("FASTA handoff mismatch")
    print(name, info["bytes"], len(trials), "verified", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assemblies", type=Path)
    parser.add_argument("panels", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--inputs", nargs="+", default=["toad", "plant", "yeast"])
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("repeat must be positive")
    sources = [*sorted((ROOT / "src").glob("*")), Path(__file__).resolve()]
    data = dict(platform=platform.platform(), binaries={name: sha(shutil.which(name)) for name in TOOLS},
                sources={str(p.relative_to(ROOT)): sha(p) for p in sources}, results={})
    for name in args.inputs:
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            _, info = prepare(args.panels if name == "toad" else args.assemblies, name, work)
            print("starting", name, info["records"], flush=True)
            measure(work, name, info, args.repeat)
            data["results"][name] = info
            args.output.write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
