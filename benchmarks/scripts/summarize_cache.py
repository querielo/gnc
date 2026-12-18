"""Verify the paired interval runs against the original queries and rebuild the tables."""
import argparse
import csv
import json
from pathlib import Path
from itertools import permutations

from benchmark_cache import FILES
from summarize_reader import BENCH, ROOT, published, read, summarize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Validate a replication and write a sibling CSV")
    source = parser.parse_args().input
    original = read("native_access")
    if source:
        report = json.loads(source.read_text())
        reference = read("cache")["results"]
    else:
        report = published("cache", "1b6710eeba870a8923c8755bb27b0647a1dd82ed78ecd47a6c3e81d4fc9d183e")
        for tool in ("gnc", "samtools", "measure_process"):
            if report["binaries"][tool] != original["binaries"][tool]:
                raise ValueError(f"{tool} changed between runs")
    if set(report["results"]) != set(original["results"]):
        raise ValueError("Unexpected collections")
    rows = []
    tex = [r"\begin{tabular}{@{}llrrrrrr@{}}", r"\toprule",
           r"Collection & Format & MB & Build s & Warm ms & Cold ms & Warm k/s & RSS MiB \\",
           r"\midrule"]
    for name, title in (("toad", "Toad"), ("plant", "Col-0"), ("yeast", "Yeast")):
        data, ref = report["results"][name], original["results"][name]
        digest = ref["fasta_sha256"]
        if data["fasta_sha256"] != digest or data["recovered"] != [digest, digest]:
            raise ValueError(f"{name} recovery mismatch")
        if not source and data["bytes"]["indexed.gnc"] != ref["setup"]["indexed.gnc"][2]:
            raise ValueError(f"{name} archive size changed")
        for batch in ("32x50", "1000x500"):
            case = data["trials"][batch]
            if source and case["regions"] != reference[name]["trials"][batch]["regions"]:
                raise ValueError(f"{name} {batch} changed regions")
            expected = ref["trials"][batch]["faidx"]["baseline"][0][-1]
            stats = {state: summarize(case[state], list(permutations(FILES)), expected)
                     for state in ("warm", "cold")}
            count = int(batch.split("x")[0])
            for tool, paths in FILES.items():
                size = sum(data["bytes"][p] for p in paths)
                setup = data["setup"][tool]
                build = sum(ms for ms, _ in setup)
                peak = max(rss for _, rss in setup) / 1024
                for state, metrics in stats.items():
                    ms, rss, q1, q3 = metrics[tool]
                    rows.append([name, batch, state, tool, size, round(build, 4), round(peak, 3),
                                 round(ms, 4), round(q1, 4), round(q3, 4), round(count * 1000 / ms),
                                 round(rss, 3)])
                if count == 1000:
                    warm, rss, *_ = stats["warm"][tool]
                    cold = stats["cold"][tool][0]
                    tex.append(f"{title} & {tool} & {size / 1e6:.3f} & {build / 1000:.3f} & "
                               f"{warm:.2f} & {cold:.2f} & {count / warm:.1f} & {rss:.1f}" + r" \\")
    tex.extend([r"\bottomrule", r"\end{tabular}"])
    csv_path = source.with_suffix(".csv") if source else BENCH / "cache_summary.csv"
    with csv_path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("collection batch state tool bytes build_ms build_peak_MiB median_ms "
                         "q1_ms q3_ms intervals_per_s median_peak_MiB").split())
        writer.writerows(rows)
    if not source:
        (ROOT / "paper/tables/cache_rows.tex").write_bytes(("\n".join(tex) + "\n").encode())


if __name__ == "__main__":
    main()
