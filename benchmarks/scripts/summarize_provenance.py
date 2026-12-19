"""Check source identities, all runs and per-row counts. Never require a particular ranking."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from benchmark_provenance import RATES, SOURCES, TOOLS
from summarize_reader import BENCH, published, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    args = parser.parse_args()
    ref = published("provenance", "ed1e5dee29fb6c525066e8b4eb0b2b718e8c01fd75e26a99c450545f292a2449")
    data = json.loads(args.input.read_bytes()) if args.input else ref
    if data["driver"] != sha(BENCH / "scripts/benchmark_provenance.py"):
        raise ValueError("driver changed")
    if set(data["results"]) != {*(f"root-{i}" for i in range(24)), *SOURCES}:
        raise ValueError("missing inputs")
    totals = defaultdict(lambda: [0, 0, 0])
    for name, result in data["results"].items():
        expected = ref["results"][name]
        if (result["input"] != expected["input"] or result["records"] != expected["records"]
                or set(result["builds"]) != set(TOOLS)):
            raise ValueError(name)
        if name in SOURCES:
            if result["original"] != SOURCES[name][1]:
                raise ValueError("original file changed")
            sample = "public"
        else:
            sample = "development" if int(name[5:]) < 12 else "additional"
        for tool, run in result["builds"].items():
            if (run["restored"] != result["input"] or run["bytes"] <= 0
                    or any(min(run[k]) <= 0 for k in ("encode", "decode", "coverage"))
                    or len(run["rows"]) != result["records"] - 1):
                raise ValueError((name, tool))
            if run["rows"] != expected["builds"][tool]["rows"]:
                raise ValueError((name, tool, "different coordinate counts"))
            for row in run["rows"]:
                values = [row[k] for k in ("expected", "reported", "correct")]
                if not 0 <= values[2] <= min(values[:2]):
                    raise ValueError((name, tool, row))
                target = totals[sample, row["group"], tool]
                for i, count in enumerate(values):
                    target[i] += count
    output = args.input.with_suffix(".csv") if args.input else BENCH / "provenance_summary.csv"
    with output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("sample group tool expected reported correct precision recall".split())
        for sample in ("development", "additional", "public"):
            groups = list(SOURCES) if sample == "public" else [*map(str, RATES), "indel25", "unrelated"]
            if sample == "additional":
                groups.append("variable25")
            for group in groups:
                for tool in TOOLS:
                    total, observed, correct = totals.pop((sample, group, tool))
                    writer.writerow([sample, group, tool, total, observed, correct,
                                     correct / observed if observed else "", correct / total if total else ""])
    if totals:
        raise ValueError("unexpected rows")


if __name__ == "__main__":
    main()
