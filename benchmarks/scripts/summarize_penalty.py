"""Verify the frozen selector and build a per-setting cost table."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from benchmark_holdout import FILES, GRASS, SPECIALISTS, TOOLS
from benchmark_penalty import FIXED, NATIVE, ROOT, check_selection, commands, sha

BENCH = ROOT / "benchmarks"
SCRIPTS = BENCH / "scripts"
PANELS = ("medicago", "manta", "toad-mt", "toad-rad")
ASSEMBLIES = ("plant", "yeast")
GROUPS = {"holdout": tuple(FILES), "prior": PANELS, **{k: (k,) for k in ASSEMBLIES}}


def read(path):
    return json.loads(path.read_text())


# Replays use the frozen encoder. Fresh measurements must match the local source.
MEASURED_SOURCE = "64fa4fd5e09b551b1486aedf3f213d2a8c204c78d03f29f9b7c42974d01066cd"

def verify(batch, history, expected_source=MEASURED_SOURCE):
    audit = history["audit"]
    if audit["source"] != expected_source or audit["driver"] != sha(SCRIPTS / "audit_native.py"):
        raise ValueError("Check assembly audit source and driver")
    binaries = history["runs"]["special"]["binaries"] | {"gnc": audit["binary"]}
    originals = batch["originals"]
    if (originals["source"] != audit["source"] or originals["binaries"] != binaries
            or originals["driver"] != sha(SCRIPTS / "benchmark_originals.py")
            or originals["results"].keys() != FILES.keys()):
        raise ValueError("Check original FASTA audit")
    for name, record in originals["results"].items():
        digest = record["fasta_sha256"]
        files = batch["holdout"]["results"][name]["originals"]
        if name != "fish" and digest != next(iter(files.values()))["input_sha256"]:
            raise ValueError((name, "different original"))
        runs = record["trials"]
        if [t["tool"] for t in runs] != list(NATIVE) or any(t["restored"] != digest for t in runs):
            raise ValueError((name, "raw recovery"))
        check_selection(runs)
        if [t["method"] for t in record["specialists"]] != SPECIALISTS:
            raise ValueError((name, "missing raw comparison"))
        for t in record["specialists"]:
            if "error" not in t and t["exact"] != (digest == t["restored"]):
                raise ValueError((name, "incorrect exactness flag"))
    structural = batch["structural"]
    if (structural["source"] != audit["source"] or structural["binaries"] != batch["prior"]["binaries"]
            or structural["driver"] != sha(SCRIPTS / "benchmark_structural.py")
            or structural["results"].keys() != FILES.keys()):
        raise ValueError("Check structural controls")
    sizes, rows = {}, []
    for group, names in GROUPS.items():
        data = batch[group]
        large = group in ASSEMBLIES
        driver = "benchmark_penalty.py" if large else "benchmark_holdout.py"
        tools = TOOLS if group == "holdout" else NATIVE
        expected = binaries if group == "holdout" else {k: binaries[k] for k in ("gnc", "measure_process")}
        if (data["source"] != audit["source"] or data["driver"] != sha(SCRIPTS / driver)
                or data["binaries"] != expected or set(data["results"]) != set(names)):
            raise ValueError((group, "driver, source, executable or input mismatch"))
        for name in names:
            record = data["results"][name]
            digest = record["fasta_sha256"]
            if large and digest != history["runs"]["special"]["results"][name]["fasta_sha256"]:
                raise ValueError((name, "different assembly input"))
            if group == "prior" and digest != audit["results"][name]["restored"]:
                raise ValueError((name, "different panel"))
            if group == "holdout":
                files = {GRASS} if name == "grass" else set(FILES[name][1])
                if record["originals"].keys() != files:
                    raise ValueError((name, "missing original"))
                for file, item in record["originals"].items():
                    if (item["input_sha256"] != item["trial"]["restored"]
                            or item["trial"]["tool"] != "gnc"
                            or (name != "grass" and item["input_sha256"] != FILES[name][1][file])):
                        raise ValueError((file, "original changed"))
                controls = structural["results"][name]
                if digest != controls["fasta_sha256"] or [t["tool"] for t in controls["trials"]] != list(FIXED):
                    raise ValueError((name, "structural inputs"))
                for t in controls["trials"]:
                    enc, _, dec, _ = commands(t["tool"], [])
                    if (t["restored"] != digest or t["commands"] != [enc.replace("--max", "--max --no-panel"), dec]):
                        raise ValueError((name, "structural control"))
            trials = record["trials"]
            rounds = 1 if large else 3
            if len(trials) != rounds * len(tools):
                raise ValueError((name, "incomplete trials"))
            for i in range(0, len(trials), len(tools)):
                runs = trials[i:i + len(tools)]
                if {t["tool"] for t in runs} != set(tools):
                    raise ValueError((name, "missing setting"))
                check_selection(runs)
            sizes[name] = {}
            for tool in tools:
                runs = [t for t in trials if t["tool"] == tool]
                enc, _, dec, _ = commands(tool, ["ref.fa", "tail.fa"])
                if any(t["restored"] != digest or t["commands"] != [enc, dec] for t in runs):
                    raise ValueError((name, tool, "decode or command mismatch"))
                if tool in NATIVE and len({(t["bytes"], t["sha256"]) for t in runs}) != 1:
                    raise ValueError((name, tool, "unstable archive"))
                if (group == "prior" and tool == "gnc"
                        and runs[0]["sha256"] != audit["results"][name]["sha256"]):
                    raise ValueError((name, "audit mismatch"))
                size = median(t["bytes"] for t in runs)
                sizes[name][tool] = size
                cost = [round(median(t[op][i] for t in runs), 4)
                        for op in ("encode", "decode") for i in (0, 1)]
                rows.append([name, tool, rounds, size, *cost])
    with (BENCH / "penalties_summary.csv").open("w", newline="") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow("input tool runs bytes encode_ms encode_rss_kib decode_ms decode_rss_kib".split())
        table.writerows(rows)
    return sizes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    batch = {k: read(folder / (k + ".json")) for k in (*GROUPS, "originals", "structural")}
    verify(batch, read(BENCH / "assemblies.json"), sha(ROOT / "src/gnc.cpp"))
    (BENCH / "penalties.json").write_text(json.dumps(batch, separators=(",", ":")) + "\n", newline="\n")
