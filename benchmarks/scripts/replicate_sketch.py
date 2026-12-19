"""Repeat the packed sketch comparison on Col-0 and scurvygrass."""
import json
from pathlib import Path
import platform
import shutil
from statistics import median
import subprocess
import sys
import tempfile

from benchmark_large import SOURCES
from benchmark_stream import FILES, prepare, sha, trial


def main(source, output):
    source, output = source.resolve(), output.resolve()
    root = Path(__file__).resolve().parents[2]
    prior = json.loads((root / "benchmarks/current_stream.json").read_bytes())["results"]
    output.mkdir()
    data = output.parent / "data"
    data.mkdir()
    for record, names in ((21628285, SOURCES), (22108524, FILES)):
        for name in names:
            if name.endswith(".fa.gz"):
                url = f"https://zenodo.org/records/{record}/files/{name}"
                subprocess.run(["curl", "-fsSL", "--retry", "3", url, "-o", data / name], check=True)
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        paths = {tool: source / tool for tool in ("full", "direct", "measure")}
        for tool, path in paths.items():
            shutil.copyfile(path, work / tool)
            (work / tool).chmod(0o755)
        report = {"platform": platform.platform(), "host": subprocess.check_output(["lscpu"], text=True),
                  "binaries": {tool: sha(path) for tool, path in paths.items()}, "results": {}}
        for name in ("plant", "scurvygrass"):
            print("Preparing", name, flush=True)
            result = prepare(work, name, data, data, data, prior)
            result["hashes"] = prior[name]["trials"][0][-1]
            for i in range(6):
                order = ("direct", "full") if i % 2 == 0 else ("full", "direct")
                for tool in order:
                    row = trial(work, result, tool, 21, 1000)
                    if row[-1] != result["hashes"]:
                        raise ValueError(f"{name} {tool} sketch disagrees with the reference")
                    result["trials"].append(row)
            result["median"] = {}
            for tool in ("direct", "full"):
                samples = [row for row in result["trials"] if row[0] == tool]
                result["median"][tool] = {"ms": median(row[1] for row in samples),
                                          "peak_KiB": median(row[2] for row in samples)}
            print(name, result["median"], flush=True)
            report["results"][name] = result
            (output / "sketch.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
