"""Check release measurements and generate one long-format median table."""
import csv
from itertools import permutations
from statistics import median

from benchmark_stream import CASES, CHECKS, TOOLS
from summarize_reader import BENCH, published, read, sha, summarize


def measurements():
    release = published("release", "f56a3fdb66fb720b915aa1d022f41ebc5250518534eb713857f3a4f6a4e80288")
    sketch = read("stream")
    if release["binaries"]["gnc"] != sketch["binaries"]["direct"]:
        raise ValueError("Different release executables")
    if set(release["results"]) != {"plant", "yeast", "toad"} or set(sketch["results"]) != set(CASES):
        raise ValueError("Incomplete results")
    for name, info in release["results"].items():
        digest = info["fasta_sha256"]
        queries = info["trials"]
        outputs = info["outputs"]
        if (len(queries) != 3 or outputs["sizes"] != outputs["seqkit"]
                or outputs["regions"] != outputs["samtools"]
                or any(row["restored"] != digest for row in queries)):
            raise ValueError(f"{name} failed query or recovery checks")
        runs = info["codecs"]
        tools = ["pack", "agc", "mbgc-1", "naf-1", "gzip"]
        if "gnc-before" in release["binaries"]:
            tools.append("prior")
        if [t["tool"] for t in runs] != tools + tools[::-1] + tools:
            raise ValueError("Incomplete codec trials")
        for tool in tools:
            rows = [r for r in runs if r["tool"] == tool]
            if any(r["restored"] != digest or r["bytes"] <= 0 for r in rows):
                raise ValueError(f"{name} failed {tool} round trip")
            if tool in ("prior", "pack") and any(r["sha256"] != info["archive"] for r in rows):
                raise ValueError(f"{name} changed archive")
            for operation in ("encode", "decode"):
                yield name, operation, tool, median(r["bytes"] for r in rows), [r[operation] for r in rows]
        for q in info["queries"]:
            yield name, q, q if q in ("seqkit", "samtools", "bedtools") else "gnc", "", [r[q] for r in queries]
    panels = read("specialists")
    expected = read("cohorts")["results"]
    if (panels["binaries"]["gnc"] != release["binaries"]["gnc"]
            or panels["driver"] != sha(BENCH / "scripts/benchmark_specialists.py")
            or set(panels["results"]) != set(expected)):
        raise ValueError("Panel study mismatch")
    for name, info in panels["results"].items():
        if info["fasta_sha256"] != expected[name]["fasta_sha256"]:
            raise ValueError(f"{name} source mismatch")
        for r in info["trials"]:
            if r["method"] != "gnc" and (not r["fasta_exact"] or r["bytes"] <= 0):
                raise ValueError(f"{name} recovery failed or empty archive")
        for method in ("native", "mbgc-1", "mbgc-3", "agc", "agc-large", "naf-1", "naf-22"):
            runs = [r for r in info["trials"] if r["method"] == method]
            if len(runs) != 3:
                raise ValueError(f"Missing panel trials for {method}")
            for op in ("encode", "decode"):
                yield name, op, method, median(r["bytes"] for r in runs), [r[op] for r in runs]
    for name, d in sketch["results"].items():
        if name in release["results"] and d["archive"] != release["results"][name]["archive"]:
            raise ValueError("Different bytes for the same dataset")
        summarize(d["trials"], list(permutations(TOOLS)), d["hashes"])
        for k, s in CHECKS:
            a, b = d["checks"][f"{k},{s}"]
            if a[0] != "direct" or b[0] != "full" or a[-1] != b[-1]:
                raise ValueError(f"{name} sketch mismatch")
        for tool in TOOLS:
            yield name, "sketch_paired", tool, d["bytes"], [r[1:3] for r in d["trials"] if r[0] == tool]


def codec_table(rows):
    costs = {(name, op, tool): (size, ms, peak) for name, op, tool, size, _, ms, peak, *_ in rows}
    lines = [r"\begin{tabular}{@{}llrrrrr@{}}", r"\toprule",
             r"Input & Codec & MB & Encode s & Decode s & Enc.\ MiB & Dec.\ MiB \\", r"\midrule"]
    for name, label in (("plant", "Col-0"), ("yeast", "Yeast")):
        for tool, title in (("pack", "GNC pack"), ("agc", "AGC"), ("mbgc-1", "MBGC 1"),
                            ("naf-1", "NAF 1"), ("gzip", "gzip 6")):
            size, enc, enc_mem = costs[name, "encode", tool]
            _, dec, dec_mem = costs[name, "decode", tool]
            lines.append(f"{label} & {title} & {size / 1e6:.2f} & {enc / 1000:.2f} & "
                         f"{dec / 1000:.2f} & {enc_mem:.0f} & {dec_mem:.0f}" + r" \\")
            label = ""
        lines.append(r"\midrule")
    lines[-1:] = [r"\bottomrule", r"\end{tabular}"]
    (BENCH.parent / "paper/tables/codec_rows.tex").write_bytes(("\n".join(lines) + "\n").encode())


def main():
    rows = []
    for name, op, tool, size, trials in measurements():
        if any(min(t) <= 0 for t in trials):
            raise ValueError(f"Invalid cost for {op}")
        times, peaks = zip(*trials)
        rows.append((name, op, tool, size, len(trials), round(median(times), 3),
                     round(median(peaks) / 1024, 3), round(min(times), 3), round(max(times), 3)))
    with (BENCH / "release_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("input operation tool bytes runs median_ms median_peak_MiB min_ms max_ms".split())
        writer.writerows(rows)
    codec_table(rows)


if __name__ == "__main__":
    main()
