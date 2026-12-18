"""Validate the cold sensitivity runs and regenerate their medians."""
import argparse
import csv
import json
from itertools import permutations
from pathlib import Path

from summarize_reader import BENCH, published, summarize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    source = parser.parse_args().input
    ref = published("readahead", "897f2051fc81681bc45a9f1c6f0d71597c8b8241aec1decc8c01e65685977ce5")
    results = json.loads(source.read_text()) if source else ref
    rows = []
    orders = list(permutations(("prior", "compat", "indexed")))
    for name in ("plant", "yeast", "worm"):
        for count in ("8", "128", "2048"):
            case = results[name][count]
            original = ref[name][count]
            if case["regions"] != original["regions"] or case["gold"] != original["gold"]:
                raise ValueError(f"{name} {count} changed queries")
            for method, stats in summarize(case["runs"], orders, case["gold"]).items():
                rows.append([name, count, method, *(round(x, 4) for x in stats)])
    output = source.with_suffix(".csv") if source else BENCH / "readahead_summary.csv"
    with output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("collection count method median_ms median_peak_MiB q1_ms q3_ms".split())
        writer.writerows(rows)


if __name__ == "__main__":
    main()
