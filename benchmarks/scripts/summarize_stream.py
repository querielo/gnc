"""Verify the paired streaming reader results and regenerate the CSV and paper table."""
import csv
from itertools import permutations

from benchmark_stream import CASES, CHECKS, TOOLS
from summarize_reader import BENCH, ROOT, published, summarize


def main():
    report = published("stream", "50bcdf86db05c027677d4ec1ee2a54fc4648eec90455564e0f7e2a3a2090e829")
    baseline = report
    report = published("current_stream", "b2ce5bf157c7aa2582584536b0bc5b23143f932ee9c650957eaf5402c3cf23da")
    prev = published("packed", "b330a8459f14e9a5b40b34036b8b216500b58696501f0963f04f9502723ec085")
    if set(report["results"]) != set(CASES):
        raise ValueError("Missing or unexpected collection")
    rows = []
    tex = [r"\begin{tabular}{@{}lrrrrrrr@{}}", r"\toprule",
           r"Collection & Mb & Full ms & Prior ms & Direct ms & Full MiB & Prior MiB & Direct MiB \\",
           r"\midrule"]
    for name, title in zip(CASES, ("Col-0", "Scurvygrass", "Yeast", "ScRAP", "Worm", "Spurge")):
        d = report["results"][name]
        old = baseline["results"][name]
        if any(d[k] != old[k] for k in ("input", "bases", "records", "hashes", "gaps")):
            raise ValueError(f"{name} input or output changed")
        if name in prev["results"]:
            ref = prev["results"][name]
            if (any(old[k] != ref[k] for k in ("input", "archive", "bases", "records", "bytes"))
                    or d["hashes"] != ref["trials"][0][-1]):
                raise ValueError("Changed baseline")
        if (min(d["bases"], d["records"], d["bytes"]) <= 0 or d["gaps"] < 0
                or any(len(bytes.fromhex(d[k])) != 32 for k in ("input", "archive", "hashes"))):
            raise ValueError("Invalid archive or digest")
        for k, s in CHECKS:
            pair = d["checks"][f"{k},{s}"]
            if ([t[0] for t in pair] != ["direct", "full"] or pair[0][-1] != pair[1][-1]
                    or len(bytes.fromhex(pair[0][-1])) != 32 or any(min(t[1:3]) <= 0 for t in pair)):
                raise ValueError("Incorrect extended sketch")
        stats = summarize(d["trials"], list(permutations(TOOLS)), d["hashes"])
        for method, (ms, mib, q1, q3) in stats.items():
            rows.append([name, d["records"], d["bases"], method, d["bytes"],
                         *[round(x, 3) for x in (ms, q1, q3, mib)]])
        line = [title, f'{d["bases"]/1e6:.0f}']
        line.extend(f"{stats[t][i]:.0f}" for i in (0, 1) for t in TOOLS)
        tex.append(" & ".join(line) + r" \\")
    tex.extend([r"\bottomrule", r"\end{tabular}"])
    with (BENCH / "current_stream.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("collection,records,bases,method,bytes,median_ms,q1_ms,q3_ms,median_MiB".split(","))
        writer.writerows(rows)
    (ROOT / "paper/tables/stream_rows.tex").write_bytes(("\n".join(tex) + "\n").encode())


if __name__ == "__main__":
    main()
