"""Validate the tuning probes and write descriptive summaries with all settings."""
import csv
from itertools import permutations
from statistics import median, quantiles

from benchmark_sensitivity import LEVELS
from summarize_mapping import validate
from summarize_reader import BENCH, published, read


def main():
    report = published("sensitivity", "6b7f414ecb7901ad3aa4d4a047b43e782e42ce779645b3a76caa57d4ead2a8dd")
    truth = published("score_truth", "099c2454388730b026ef81c3abd9beb89e1f1aaa8bb4b8b61bbba8aed10f6986")
    if tuple(truth) != LEVELS or truth["default"] != read("before_indexed_truth"):
        raise ValueError("unmatched labelled runs")
    expected = [(r["scenario"], r["input_sha256"]) for r in truth["default"]["results"]]
    for level in LEVELS:
        rows = validate(level, report["binaries"][level], truth[level])
        if [(r["scenario"], r["input_sha256"]) for r in rows] != expected:
            raise ValueError("different labelled inputs")
    reports = [read("before_mapping_truth"), read("before_pack_truth"), *(truth[level] for level in LEVELS)]
    by_rate = [[r for r in report["per_record"] if r["scenario"] == "divergence_ladder"]
               for report in reports]
    with (BENCH / "divergence.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("substitutions_pct encoding true_anchors reported correct precision recall".split())
        for method, records in zip(("structural", "pack", "index32", "index64", "index128"), by_rate):
            if [r["record"] for r in records] != [1, 2, 3, 4]:
                raise ValueError("incomplete divergence series")
            for rate, row in zip((1, 5, 12, 25), records):
                correct, total = row["coordinate_strand_correct"], row["true_anchored"]
                observed = row["reported_anchored"]
                writer.writerow([rate, method, total, observed, correct,
                                 correct / observed if observed else "", correct / total])
    ranges = read("ranges")
    if report["binaries"]["default"] != ranges["binaries"]["gnc"]:
        raise ValueError("different default build")
    sizes = report["sizes"]
    if tuple(sizes) != tuple(ranges["results"]) or set(report["panels"]) != {"fly-7", "fly-8", "fly-9"}:
        raise ValueError("incomplete probes")
    lines = []
    for name, result in ranges["results"].items():
        sample = sizes[name]
        if (sample["input"] != result["fasta_sha256"] or sample["bytes"]["default"] != result["GNC"][3]
                or tuple(sample["bytes"]) != LEVELS or min(sample["bytes"].values()) <= 0):
            raise ValueError(name)
        for level, score in zip(LEVELS, (32, 64, 128)):
            lines.append([name, "copy_score", score, sample["bytes"][level], "", "", "", "", ""])
    order = [k for triple in permutations(LEVELS) for k in triple]
    for name, result in report["panels"].items():
        trials = result["trials"]
        if ([r[0] for r in trials] != order or any(min(r[1:3]) <= 0 for r in trials)
                or len(bytes.fromhex(result["hash"])) != 32):
            raise ValueError(name)
        for level, weight in zip(LEVELS, (2, 4, 8)):
            rows = [r for r in trials if r[0] == level]
            routes = {r[3] for r in rows}
            if len(routes) != 1:
                raise ValueError("unstable planner")
            times = quantiles([r[1] for r in rows], method="inclusive")
            mib = median(r[2] for r in rows) / 1024
            lines.append([name, "event_weight", weight, "", routes.pop(), *(round(x, 4) for x in (*times, mib))])
    with (BENCH / "sensitivity_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("input parameter value bytes route q1_ms median_ms q3_ms median_peak_MiB".split())
        writer.writerows(lines)


if __name__ == "__main__":
    main()
