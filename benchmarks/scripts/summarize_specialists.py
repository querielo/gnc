#!/usr/bin/env python3
"""Check all trials, then regenerate the specialist CSV."""
import csv
import json
from pathlib import Path
from statistics import median, quantiles

from benchmark_independent import FILES, SPECIALISTS

from benchmark_attack import sha
from summarize_large import checked_sizes
from summarize_penalty import read, verify

bench = Path(__file__).resolve().parents[1]
raw = json.loads((bench / "specialists.json").read_text())
prior = json.loads((bench / "cohorts.json").read_text())
if (raw["driver"] != sha(bench / "scripts/benchmark_specialists.py")
        or raw["sources"] != prior["reference"]
        or set(raw["results"]) != set(prior["results"])):
    raise ValueError("Check driver and cohort identities")

with (bench / "titles.csv").open() as f:
    titles = {r["input"]: r for r in csv.DictReader(f)}

summary = []
for name, record in raw["results"].items():
    original = prior["results"][name]
    if record["fasta_sha256"] != original["fasta_sha256"]:
        raise ValueError(name)
    sizes = {}
    for method in raw["methods"]:
        trials = [t for t in record["trials"] if t["method"] == method]
        count = 1 if method == "structural" else 3
        if method.startswith("jarvis"):
            count = 0 if method == "jarvis-25" and name.endswith("-swap") else 1
        if len(trials) != count:
            raise ValueError((name, method, count))
        if not count:
            continue
        if any(t["fasta_exact"] != (method != "gnc") for t in trials):
            raise ValueError((name, method, "unexpected FASTA preservation"))
        if method == "gnc" and any(t["sha256"] != original["storage"]["gnc"]["rows.gnc"][1]
                                   for t in trials):
            raise ValueError(f"{name} GNC archive differs from sketch experiment")
        lengths = [t["bytes"] for t in trials]
        if method == "native" and len({t["sha256"] for t in trials}) != 1:
            raise ValueError(f"{name} inconsistent native archive")
        sizes[method] = median(lengths)
        times = [median(t[op][i] for t in trials)
                 for op in ("encode", "decode") for i in range(2)] if count > 1 else [""] * 4
        summary.append([name, method, count, trials[0]["fasta_exact"], min(lengths),
                        sizes[method], max(lengths), *times])
    title = titles[name]
    if (title["restored_sha256"] != record["fasta_sha256"]
            or int(title["total_bytes"]) != sizes["gnc"] + int(title["title_bytes"])):
        raise ValueError(f"{name} title verification failed")

extra = json.loads((bench / "windows.json").read_text())
methods = {"native", "mbgc-1", "mbgc-3", "naf-1", "naf-22"}
if (extra["source"] != raw["source"] or extra["sources"] != raw["sources"]
        or extra["methods"] != {m: raw["methods"][m] for m in methods}
        or any(raw["binaries"][k] != v for k, v in extra["binaries"].items())
        or any(sha(bench / "scripts" / k) != v for k, v in extra["scripts"].items())
        or set(extra["results"]) != {"fly-4", "fly-5", "fly-6"}):
    raise ValueError("Check additional window identities and settings")
for name, record in extra["results"].items():
    trials = record["trials"]
    if len(trials) != len(methods) or {t["method"] for t in trials} != methods:
        raise ValueError(name)
    for t in trials:
        if not t["fasta_exact"]:
            raise ValueError((name, t["method"]))
        summary.append([name, t["method"], 1, True, *([t["bytes"]] * 3), "", "", "", ""])

with (bench / "specialists_summary.csv").open("w", newline="") as out:
    table = csv.writer(out, lineterminator="\n")
    table.writerow(("input method runs fasta_exact min_bytes median_bytes max_bytes "
                    "encode_ms encode_rss_kib decode_ms decode_rss_kib").split())
    table.writerows(summary)

new = json.loads((bench / "independent.json").read_text())
layouts = json.loads((bench / "layout.json").read_text())
previous = raw["results"] | extra["results"]
external = {"medicago": "Medicago", "manta": "Manta", "toad-mt": "Toad mt", "toad-rad": "Toad RAD"}
originals = {k + "-original" for k in external if k != "medicago"}
if (new["source"] != raw["source"]
        or any(sha(bench / "scripts" / k) != v for k, v in new["scripts"].items())
        or any(list(v) != new["files"][k] for k, v in FILES.items())
        or any(raw["methods"][k] != cmd for k, cmd in new["methods"].items())
        or set(new["results"]) != set(previous) | set(external) | originals
        or set(layouts["results"]) != originals
        or layouts["driver"] != sha(bench / "scripts/benchmark_layout.py")
        or any(new["binaries"][k] != v for k, v in layouts["binaries"].items())):
    raise ValueError("Check independent benchmark sources, tools and settings")

timings = []
speed = {}
for name, record in new["results"].items():
    digest = record["fasta_sha256"]
    runs = record["trials"]
    tools = ["gnc", "gnc-prior"] + (SPECIALISTS if name in external else [])
    groups = {tool: [r for r in runs if r["method"] == tool] for tool in tools}
    if set(groups) != {r["method"] for r in runs}:
        raise ValueError(name)
    hashes = set()
    for tool, group in groups.items():
        native = tool in ("gnc", "gnc-prior")
        if len(group) != (6 if native else 3):
            raise ValueError((name, tool))
        for r in group:
            if native:
                hashes.add(r["sha256"])
            if not (r["restored"] == digest if native else r["fasta_exact"]):
                raise ValueError((name, tool, "decode mismatch"))
    if name in previous:
        if digest != previous[name]["fasta_sha256"]:
            raise ValueError(name)
        hashes.update(t["sha256"] for t in previous[name]["trials"] if t["method"] == "native")
    if len(hashes) != 1:
        raise ValueError((name, "archive mismatch"))
    pairs = [a["encode"][0] / b["encode"][0] for a, b in zip(groups["gnc-prior"], groups["gnc"])]
    q1, speed[name], q3 = quantiles(pairs, n=4, method="inclusive")
    for tool, group in groups.items():
        size = int(median(t["bytes"] for t in group))
        costs = [round(median(t[op][i] for t in group), 4)
                 for op in ("encode", "decode") for i in (0, 1)]
        ratios = [round(x, 4) for x in (q1, speed[name], q3)] if tool == "gnc" else [""] * 3
        timings.append([name, tool, len(group), True, size, *costs, *ratios])
    if name in originals:
        layout = layouts["results"][name]
        checks = layout["trials"]
        if (layout["fasta_sha256"] != digest or digest != FILES[name.removesuffix("-original")][2]
                or sorted(t["method"] for t in checks) != sorted(SPECIALISTS)):
            raise ValueError(name)
        for t in checks:
            if "error" in t or t["exact"] != (t["restored"] == digest):
                raise ValueError((name, t))
            timings.append([name, t["method"], 1, t["exact"], t["bytes"], *([""] * 7)])

checked_sizes(new)
verify(read(bench / "penalties.json"), read(bench / "assemblies.json"))

with (bench / "independent_summary.csv").open("w", newline="") as out:
    table = csv.writer(out, lineterminator="\n")
    table.writerow(("input method runs fasta_exact median_bytes encode_ms encode_rss_kib "
                    "decode_ms decode_rss_kib speedup_q1 speedup_median speedup_q3").split())
    table.writerows(timings)
