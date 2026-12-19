"""Check the frozen comparison and emit per-group counts and paired trial medians."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from random import Random
from statistics import median, quantiles

from benchmark_gap_cost import BUILDS
from benchmark_gaps import AXT, SOURCES, TOOLS
from summarize_reader import BENCH, published, sha


HELD_OUT_PAIRS = {"sheep-cow", "macaque-baboon", "rabbit-guinea"}


def paired_intervals(data, output):
    # One independent unit is a simulated root, including both builds.
    rng = Random(948)
    pairs = [data["results"][f"held-{i}"]["builds"] for i in range(32)]
    samples = [rng.choices(range(len(pairs)), k=len(pairs)) for _ in range(10000)]
    with output.open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow("group improved roots gain_pp lo_pp hi_pp".split())
        for j, first in enumerate(pairs[0]["gnc"]["rows"]):
            if first["group"] == "unrelated":
                continue
            delta, labels = [], []
            for pair in pairs:
                old, new = (pair[t]["rows"][j] for t in TOOLS)
                if old["group"] != first["group"] or new["group"] != first["group"] or old["expected"] != new["expected"]:
                    raise ValueError("unmatched root")
                delta.append(new["correct"] - old["correct"])
                labels.append(new["expected"])
            def gain(ids):
                return 100 * sum(delta[i] for i in ids) / sum(labels[i] for i in ids)
            pct = quantiles(map(gain, samples), n=40, method="inclusive")
            w.writerow([first["group"], sum(x > 0 for x in delta), len(delta),
                        *[round(x, 3) for x in (gain(range(len(pairs))), pct[0], pct[-1])]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="directory with new gaps.json and gap_cost.json")
    args = parser.parse_args()
    folder = args.folder or BENCH
    reference = published("gaps", "01f4c89eb9956abefd72c7e965cf5709307ad49c775ffe35969bba916364fb32")
    saved = published("gap_cost", "cf4c27609b31f3ac4e0b2901717dec44b4fe8f4109027837bcb861692d139333")
    data = json.loads((folder / "gaps.json").read_bytes())
    costs = json.loads((folder / "gap_cost.json").read_bytes())
    for name, run, tools in [("gaps", data, TOOLS), ("gap_cost", costs, BUILDS)]:
        if run["driver"] != sha(BENCH / f"scripts/benchmark_{name}.py") or set(run["binaries"]) != set(tools):
            raise ValueError(f"{name} driver or builds changed")
    if any(costs["binaries"][k] != v for k, v in data["binaries"].items()):
        raise ValueError("unmatched controls")
    if data["results"].keys() != reference["results"].keys() or costs["results"].keys() != saved["results"].keys():
        raise ValueError("incomplete inputs")
    if not HELD_OUT_PAIRS <= AXT.keys():
        raise ValueError("held-out alignment missing")
    totals = defaultdict(list)
    for name, case in data["results"].items():
        ref = reference["results"][name]
        if case["input"] != ref["input"] or case["records"] != ref["records"] or set(case["builds"]) != set(TOOLS):
            raise ValueError(name)
        if name in SOURCES and case["original"] != SOURCES[name][1]:
            raise ValueError("original recovery")
        sample = "development"
        if name.startswith("held-") or name.rsplit("-", 1)[0] in HELD_OUT_PAIRS:
            sample = "held"
        for tool, run in case["builds"].items():
            if (run["restored"] != case["input"] or run["rows"] != ref["builds"][tool]["rows"]
                    or run["bytes"] <= 0 or len(run["rows"]) != case["records"] - 1
                    or any(min(run[k]) <= 0 for k in ("encode", "decode", "coverage"))):
                raise ValueError((name, tool))
            for r in run["rows"]:
                if not 0 <= r["correct"] <= min(r["reported"], r["expected"]):
                    raise ValueError(r)
                group = name.split("-")[0] if name.startswith(("held-", "pilot-", "repeat-")) else "public"
                totals[sample, group, r["group"], tool].append(r)
    with (folder / "gaps_summary.csv").open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow("sample cohort group tool rows expected reported correct precision recall min_recall".split())
        for key, rows in sorted(totals.items()):
            e, p, c = [sum(r[k] for r in rows) for k in ("expected", "reported", "correct")]
            low = min((r["correct"]/r["expected"] for r in rows if r["expected"]), default="")
            w.writerow([*key, len(rows), e, p, c, c/p if p else "", c/e if e else "", low])
    paired_intervals(data, folder / "gap_intervals.csv")
    metrics = "bytes index_bytes encode_ms encode_KiB decode_ms decode_KiB export_ms export_KiB".split()
    by_cohort = defaultdict(list)
    with (folder / "gap_cost.csv").open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["root", "tool", *metrics])
        for name, case in costs["results"].items():
            ref = data["results"][name]
            runs = case["builds"]
            if case["input"] != ref["input"] or set(runs) != set(BUILDS):
                raise ValueError(name)
            if runs["gnc"]["mapping"] != runs["gnc-parse-only"]["mapping"]:
                raise ValueError("mapping changed")
            for tool, run in runs.items():
                trials = run["trials"]
                if (not 0 < run["index"] < run["size"] or [t[0] for t in trials] != list(range(6))
                        or any(len(t) != 7 or min(t[1:]) <= 0 for t in trials)
                        or tool in TOOLS and run["archive"] != ref["builds"][tool]["archive"]):
                    raise ValueError((name, tool))
                values = [run["size"], run["index"], *map(median, list(zip(*trials))[1:])]
                w.writerow([name, tool, *values])
                by_cohort[name.split("-")[0], tool].append(values)
    with (folder / "gap_cost_summary.csv").open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["cohort", "tool", "roots", *metrics])
        for key, rows in sorted(by_cohort.items()):
            w.writerow([*key, len(rows), *(round(median(col), 6) for col in zip(*rows))])


if __name__ == "__main__":
    main()
