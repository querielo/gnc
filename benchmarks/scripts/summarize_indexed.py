#!/usr/bin/env python3
"""Summarize paired trial timings without treating repeated runs as new datasets."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median, quantiles

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--cohorts", action="store_true")
series = "cohorts" if parser.parse_args().cohorts else "indexed"
raw = json.loads((root / f"benchmarks/{series}.json").read_text())
records = []


def summarize(methods, rows):
    for method in methods:
        times = [r[method][0] for r in rows]
        q1, _, q3 = quantiles(times, method="inclusive")
        ratios = [r[method][0] / r["gnc"][0] for r in rows]
        lo, mid, hi = quantiles(ratios, method="inclusive")
        yield (method, median(times), q1, q3, median(r[method][1] for r in rows),
               mid, lo, hi)


for name, data in raw["results"].items():
    builds = {method: [] for method in data["storage"]}
    for method, *steps in data["builds"]:
        builds[method].append([sum(t for t, _ in steps), max(mem for _, mem in steps)])
    for method, times in builds.items():
        sizes = data["storage"][method]
        total = sum(v[0] for v in sizes.values())
        extra = sum(v[0] for k, v in sizes.items() if k.endswith((".gzi", ".fai")))
        q1, q2, q3 = quantiles([t for t, _ in times], method="inclusive")
        records.append([name, "build", "-", method, len(times), total, extra,
                        q2, q1, q3, median(m for _, m in times), "", "", ""])
    for cache in ("cold", "warm"):
        for task in ("range", "sketch"):
            rows = [r for q, c, r in data["trials"] if c == cache and
                    (q == "sketch") == (task == "sketch")]
            for method, *values in summarize(rows[0], rows):
                records.append([name, task, cache, method, len(rows), "", "", *values])

with (root / f"benchmarks/{series}_summary.csv").open("w", newline="") as out:
    table = csv.writer(out, lineterminator="\n")
    fields = ("input task cache method runs total_bytes sidecar_bytes median_ms q1_ms q3_ms "
              "median_rss_kib paired_time_over_gnc").split()
    if series == "cohorts":
        fields.extend(["paired_q1", "paired_q3"])
    table.writerow(fields)
    for record in records:
        table.writerow([round(x, 5) if isinstance(x, float) else x for x in record[:len(fields)]])

# Each input contributes one median, independent of its repeat count.
latex = []
if series == "cohorts":
    with (root / "benchmarks/cohort_routes.csv").open() as f:
        routes = {r["input"]: r for r in csv.DictReader(f)}
    for name, label in zip(("chloroplast", "mitochondria", "fly-1", "fly-2", "fly-3"),
                           ("Plastid", "Mito.", "Fly 1", "Fly 2", "Fly 3")):
        warm = {r[3]: r for r in records if r[:3] == [name, "sketch", "warm"]}
        sizes = {r[3]: r[5] / 1000 for r in records if r[:2] == [name, "build"]}
        affected = float(routes[name]["mean_affected_percent"])
        times = [warm[m][7] for m in ("gnc", "decoded", "partition", "bgzf", "zstd", "xor")]
        latex.append(f"{label} & {affected:.2f} & {sizes['gnc']:.1f} & {sizes['xor']:.1f} & "
                     + " & ".join(f"{t:.1f}" for t in times) + r" \\")
    template = r"""\begin{tabular}{@{}lrrrrrrrrr@{}}
\toprule
Panel & Changed (\%) & G kB & X kB & Direct & Heap & Partition & BGZF & Zstd & XOR \\
\midrule
ROWS
\bottomrule
\end{tabular}"""
    (root / f"paper/tables/{series}_rows.tex").write_text(template.replace("ROWS", "\n".join(latex)) + "\n", newline="\n")
