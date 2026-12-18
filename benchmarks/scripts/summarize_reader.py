"""Check paired observations and regenerate the reader CSV."""
import csv
from itertools import permutations
import json
from pathlib import Path
from statistics import median, quantiles

from benchmark_attack import sha

ROOT = Path(__file__).resolve().parents[2]
PANELS = ("chloroplast", "mitochondria", "fly-1", "fly-2", "fly-3")
LARGE = ("yeast", "plant")
TASKS = ("bed", "sketch")
TOOLS = ("full", "virtual", "reader")

BENCH = ROOT / "benchmarks"


def read(name):
    return json.loads((BENCH / (name + ".json")).read_text())


def summarize(trials, orders, expected):
    tools = orders[0]
    if [t[0] for t in trials] != [t for order in orders for t in order]:
        raise ValueError("Unbalanced trials")
    if any(h != expected or not (0 < ms < float("inf")) or rss <= 0 for _, ms, rss, h in trials):
        raise ValueError("Check outputs and measurements")
    result = {}
    for tool in tools:
        times = [ms for t, ms, _, _ in trials if t == tool]
        memory = [rss / 1024 for t, _, rss, _ in trials if t == tool]
        q1, _, q3 = quantiles(times, method="inclusive")
        result[tool] = (median(times), median(memory), q1, q3)
    return result


# Pin the archived trials, including their build and source hashes.
def published(name, expected):
    if sha(BENCH / (name + ".json")) != expected:
        raise ValueError(f"{name} observations differ from the paper")
    return read(name)


def main():
    report = published("reader", "6b2e55a08f23a19a453fc40e98ea08e42d8b151bb54f0c8fb472d5a59b894d8a")
    subset = read("restriction")
    if (subset["source"] != sha(BENCH / "scripts/benchmark_restriction.py")
            or subset["binaries"]["reader"] != read("ranges")["binaries"]["gnc"]
            or any(report["binaries"][k] != subset["binaries"][k] for k in ("measure", "virtual"))
            or subset["keep"] != list(range(127, 0, -2))):
        raise ValueError("Check subset controls")
    panels, assemblies = read("cohorts")["results"], read("penalties")
    if set(report["results"]) != set(PANELS + LARGE) or set(subset["results"]) != set(PANELS):
        raise ValueError("Unexpected collection")
    rows = []
    for name in PANELS + LARGE:
        data = report["results"][name]
        original = panels[name] if name in PANELS else assemblies[name]["results"][name]
        if (data["input"] != original["fasta_sha256"]
                or any(data[k] != original[k] for k in ("records", "bases"))):
            raise ValueError((name, "input changed"))
        operations = {}
        for op in TASKS:
            stats = summarize(data[op], list(permutations(TOOLS)), data[op + "_sha256"])
            operations[op] = stats
        if name in PANELS:
            case = subset["results"][name]
            if case["archive"] != original["storage"]["gnc"]["rows.gnc"][1]:
                raise ValueError(name)
            orders = [("virtual", "reader"), ("reader", "virtual")] * 3
            operations["subset"] = summarize(case["trials"], orders, case["output"])
        for op, stats in operations.items():
            for t, metrics in stats.items():
                rows.append([name, op, t, *[round(v, 4) for v in metrics]])
    with (BENCH / "reader_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("input operation tool median_ms median_peak_mib q1_ms q3_ms".split())
        writer.writerows(rows)


if __name__ == "__main__":
    main()
