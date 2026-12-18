"""Archive-size sensitivity. Reuse the default AGC and indexed GNC measurements."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile

from benchmark_large import measure, sha, timed
from benchmark_ranges import CASES, build_one
from benchmark_stream import inputs
from range_inputs import fixture


def extra(work, folder, name):
    records = []
    for fasta in inputs(name, folder, folder, folder):
        for part in fasta.split(b">")[1:]:
            seq = b"".join(part.splitlines()[1:]).upper()
            if name == "spurge":
                seq = seq.replace(b"-", b"")
            records.append(f">S{len(records)}\n".encode() + seq + b"\n")
    (work / "in.fa").write_bytes(b"".join(records))
    (work / "ref.fa").write_bytes(records[0])
    (work / "tail.fa").write_bytes(b"".join(records[1:]))
    digest = sha(work / "in.fa")
    pack = build_one(work, "gnc pack --index in.fa block.gnc", "block.gnc")
    timed(work, "gnc unpack block.gnc restored")
    if sha(work / "restored/in.fa") != digest:
        raise ValueError(f"{name} GNC recovery")
    samples = ["ref.fa", "tail.fa"]
    return samples, dict(fasta_sha256=digest, records=len(records), GNC=pack,
                         restored=digest, default=measure(work, "agc", samples, digest))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("ranges", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    base = json.loads(args.ranges.read_bytes())
    for tool in ("gnc", "agc"):
        if sha(shutil.which(tool)) != base["binaries"][tool]:
            raise ValueError("use the range benchmark binaries")
    results = {}
    for name in ("spurge", "scrap", *CASES):
        print(name, flush=True)
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            if name in CASES:
                samples, data = fixture(args.folder, name, work)
                if data["fasta_sha256"] != base["results"][name]["fasta_sha256"]:
                    raise ValueError(name)
            else:
                samples, data = extra(work, args.folder, name)
            data["large"] = measure(work, "agc-large", samples, data["fasta_sha256"])
            results[name] = data
            args.output.write_text(json.dumps(results, indent=2) + "\n")
