"""Paired Linux faidx trials with verified warm and cold guest data pages."""
import argparse
import json
import platform
import shutil
import subprocess
import tempfile
from itertools import permutations
from pathlib import Path

from benchmark_indexed import prepare as set_cache
from benchmark_large import prepare
from benchmark_native_access import ROOT, batches
from benchmark_specialists import sha, timed

FILES = {"FASTA": ["in.fa", "in.fa.fai"],
         "BGZF": ["in.fa.gz", "in.fa.gz.fai", "in.fa.gz.gzi"],
         "GNC": ["indexed.gnc"]}
COMMANDS = {"FASTA": "samtools faidx -n 60 in.fa -r regions",
            "BGZF": "samtools faidx -n 60 in.fa.gz -r regions",
            "GNC": "gnc faidx --zero-decode indexed.gnc -r regions"}


def measure(work, name, args):
    _, info = prepare(args.small if name == "toad" else args.large, name, work)
    info["setup"] = {
        "FASTA": [timed(work, "samtools faidx in.fa")],
        "BGZF": [timed(work, "bgzip -c in.fa", "in.fa.gz"), timed(work, "samtools faidx in.fa.gz")],
        "GNC": [timed(work, "gnc pack --index in.fa indexed.gnc")],
    }
    info["bytes"] = {f: (work / f).stat().st_size for files in FILES.values() for f in files}
    subprocess.run(["gnc", "unpack", "indexed.gnc", "restored"], cwd=work, check=True)
    with (work / "decoded").open("wb") as out:
        subprocess.run(["bgzip", "-dc", "in.fa.gz"], cwd=work, stdout=out, check=True)
    info["recovered"] = [sha(work / f) for f in ("restored/in.fa", "decoded")]
    if set(info["recovered"]) != {info["fasta_sha256"]}:
        raise ValueError(f"{name} recovery mismatch")

    trials = info["trials"] = {}
    for batch in batches(work):
        case = trials[batch] = {"regions": sha(work / "regions"), "warm": [], "cold": []}
        expected = None
        for turn, order in enumerate(permutations(COMMANDS)):
            for state in (("warm", "cold") if turn % 2 == 0 else ("cold", "warm")):
                for tool in order:
                    set_cache([work / f for f in FILES[tool]], state == "cold")
                    result = timed(work, COMMANDS[tool], "answer")
                    digest = sha(work / "answer")
                    if expected and expected != digest:
                        raise ValueError((name, batch, state, tool, digest))
                    expected = digest
                    case[state].append([tool, *result, digest])
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("small", "large", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    scripts = Path(__file__).resolve().parent
    sources = [*ROOT.glob("src/*"), ROOT / "CMakeLists.txt", Path(__file__).resolve(),
               *(scripts / f"benchmark_{s}.py" for s in
                 ("native_access", "large", "independent", "specialists", "indexed", "attack"))]
    report = dict(platform=platform.platform(),
                  sources={p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(sources)},
                  binaries={tool: sha(shutil.which(tool)) for tool in
                            ("gnc", "samtools", "bgzip", "measure_process")}, results={})
    for name in ("toad", "plant", "yeast"):
        print(name, flush=True)
        with tempfile.TemporaryDirectory(dir='/var/tmp') as folder:
            report["results"][name] = measure(Path(folder), name, args)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
