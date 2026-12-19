"""Time direct panel restriction against the old row-materializing subset."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from benchmark_attack import sha, writefa
from cohorts import datasets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tools", type=Path)
    parser.add_argument("panels", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prior = json.loads((Path(__file__).resolve().parents[1] / "cohorts.json").read_text())["results"]
    keep = list(range(127, 0, -2))
    csv = ",".join(map(str, keep))
    order = ("virtual", "reader")
    report = dict(source=sha(__file__), keep=keep, results={})
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        for t in (*order, "measure"):
            shutil.copy(args.tools / t, work)
        report["binaries"] = {t: sha(work / t) for t in (*order, "measure")}
        for name, rows, _ in datasets(args.panels):
            writefa(work / "in.fa", rows)
            subprocess.run(["./reader", "c", "-t", "1", "--max", "--index", "--aligned",
                            "in.fa", "rows.gnc"], cwd=work, check=True)
            digest = sha(work / "rows.gnc")
            if digest != prior[name]["storage"]["gnc"]["rows.gnc"][1]:
                raise ValueError(f"{name} input changed")
            case = dict(archive=digest, trials=[])
            report["results"][name] = case
            for i in range(6):
                for t in order if i % 2 == 0 else reversed(order):
                    (work / "part.gnc").unlink(missing_ok=True)
                    (work / "rows.gnc").read_bytes()
                    flags = ["--zero-decode"] if t == "reader" else []
                    subprocess.check_output(["./measure", "log", "./" + t, "subset", *flags,
                                             "rows.gnc", csv, "part.gnc"], cwd=work)
                    ms, rss = (work / "log").read_text().split()
                    h = sha(work / "part.gnc")
                    if h != case.setdefault("output", h):
                        raise ValueError((name, t, "subset bytes changed"))
                    case["trials"].append([t, float(ms), int(rss), h])
            subprocess.run(["./reader", "d", "part.gnc", "out.fa"], cwd=work, check=True)
            got = (work / "out.fa").read_text().split(">")[1:]
            if ["".join(r.splitlines()[1:]) for r in got] != [rows[j] for j in keep]:
                raise ValueError(f"{name} record selection changed")
            print(name, h, flush=True)
    args.output.write_text(json.dumps(report, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
