"""Check the paired runs. Write a separate CSV for independent replications."""
import argparse
import csv
from itertools import permutations
import json
from pathlib import Path

from benchmark_ranges import CASES, FILES, order
from summarize_reader import BENCH, ROOT, published, read, summarize


def check_sizes(report, source):
    ref = published("sizes", "7ff14292c96273b5de1576245c262f5b625f6ddb7a2622b35da85d6e0fc9c36f")
    results = json.loads(source.read_text()) if source else ref
    if set(results) != {"spurge", "scrap", *CASES}:
        raise ValueError("Missing size controls")
    for name, run in results.items():
        digest = ref[name]["fasta_sha256"]
        if run["fasta_sha256"] != digest or run["large"]["restored"] != digest:
            raise ValueError(f"{name} size control failed")
        if name in CASES:
            if digest != report["results"][name]["fasta_sha256"]:
                raise ValueError("Unmatched input")
        elif (digest != run["default"]["restored"] or digest != run["restored"]
              or digest != read("stream")["results"][name]["input"]):
            raise ValueError(f"{name} extra recovery mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--whole", action="store_true", help="single-worker whole-assembly replication")
    parser.add_argument("--sizes", type=Path)
    parser.add_argument("--parse", type=Path)
    args = parser.parse_args()
    source = args.input
    if (args.sizes or args.parse) and not source:
        parser.error("controls need --input")
    ref = published("ranges", "a888149e61c957fcaf9a43946760090e40a8575634948df5431f2eea84168628")
    if args.whole:
        if not source or args.sizes or args.parse:
            parser.error("--whole requires --input only")
        ref = published("whole", "ea0751f96bc3f65923a53c547a1e2ba6a814c70c344a3b711582a1945aaef647")
    historical = source and source.resolve() == BENCH / "updated_ranges.json"
    current = source and source.resolve() == BENCH / "gap_ranges.json"
    report = json.loads(source.read_text()) if source else ref
    if historical:
        published("updated_ranges", "6adc2a78212456116f6cc606b54411965f2d3801a843adc4064c0df77e922750")
        if report["binaries"] != read("whole")["binaries"]:
            raise ValueError("unmatched binaries")
        for name in CASES:
            if report["results"][name]["Old"][4] != ref["results"][name]["GNC"][4]:
                raise ValueError(f"{name} previous archive changed")
    if source and source.resolve() == BENCH / "gap_whole_repeat.json":
        published("gap_whole_repeat", "dc46037ad9f2c4981a9cbdf181c1fe8b0f40629243aeaf47fa83687d6e753e36")
    if current or (source and source.resolve() in (BENCH / "gap_whole.json", BENCH / "gap_whole_repeat.json")):
        former = read("updated_ranges") if current else read("whole")
        whole = published("gap_whole", "4b4be50c034d9430f522657554013170bcca0c82cbf55408e7fec9b3ad0286dd")
        if current:
            published("gap_ranges", "96f34752fb0b7478e1fa8ff0fb89f8bba0845027d48f6f1258c70fe518ba97d0")
        if (report["binaries"] != whole["binaries"] or
                any(report["binaries"][k] != v for k, v in read("gaps")["binaries"].items())):
            raise ValueError("unmatched release builds")
        for name, run in report["results"].items():
            if run["Old"][4] != former["results"][name]["GNC"][4]:
                raise ValueError(f"{name} control archive changed")
    cases = ("whole_fly",) if args.whole else CASES
    if args.whole and (report["assemblies"] != ref["assemblies"] or report["agc_threads"] != 1):
        raise ValueError("whole-assembly inputs or worker count changed")
    if tuple(report["results"]) != cases:
        raise ValueError("Missing or reordered inputs")
    previous = read("cache")
    if not source:
        if report["binaries"]["gnc-prior"] != "7055bf00691b717629e261024df6393edf68cb0872a3720884a7a7c273c2fe15":
            raise ValueError("Prior binary mismatch")
    rows, scans = [], []
    tex = [r"\begin{tabular}{@{}lrrrrrrrr@{}}", r"\toprule",
           r"Collection & AGC MB & GNC MB & Prior 32 & AGC 32 & GNC 32 & AGC 1k & GNC 1k & Warm 1k \\",
           r"\midrule"]
    orders = [order(FILES, turn) for turn in range(len(FILES))]
    for name in cases:
        data = report["results"][name]
        original = ref["results"][name]
        baseline = previous["results"].get(name, original)
        if (data["fasta_sha256"] != baseline["fasta_sha256"]
                or set(data["recovered"]) != {"AGC", "BGZF", "GNC", "Old"}
                or set(data["recovered"].values()) != {data["fasta_sha256"]}):
            raise ValueError(f"{name} recovery mismatch")
        digest = original["sketch"][0][-1]
        orders_scan = list(permutations(("Old", "Core", "GNC")))
        for method, metrics in summarize(data["sketch"], orders_scan, digest).items():
            scans.append([name, method, *(round(x, 4) for x in metrics)])
        for k in ("GNC", "Old"):
            if data[k][3] != data["bytes"][FILES[k][0]] or not 0 < data["index_bytes"][k] < data[k][3]:
                raise ValueError(f"{name} inconsistent storage totals")
        stats = {}
        for batch in ("32x50", "1000x500"):
            case = data["trials"][batch]
            if (case["regions"] != baseline["trials"][batch]["regions"]
                    or case["gold"] != original["trials"][batch]["gold"]
                    or case["bases"] != original["trials"][batch]["bases"]):
                raise ValueError(f"{name} changed interval set")
            count = int(batch.split("x")[0])
            agc_hash = next(h for t, _, _, h in original["trials"][batch]["warm"] if t == "AGC")
            for state in ("warm", "cold"):
                runs = []
                for tool, ms, rss, digest in case[state]:
                    if digest != (agc_hash if tool.startswith("AGC") else case["gold"]):
                        raise ValueError((name, batch, state, tool, "output mismatch"))
                    runs.append((tool, ms, rss, case["gold"]))
                for tool, (ms, mib, q1, q3) in summarize(runs, orders, case["gold"]).items():
                    stats[batch, state, tool] = ms
                    size = sum(data["bytes"][p] for p in FILES[tool])
                    setup = data["AGC" if tool == "AGC-p" else tool]
                    builds = setup if tool == "BGZF" else [setup[1:3]]
                    seconds = sum(t for t, _ in builds) / 1000
                    peak = max(r for _, r in builds) / 1024
                    rows.append([name, batch, state, tool, size, data["index_bytes"].get(tool, ""),
                                 round(seconds, 5), round(peak, 3), round(ms, 4), round(q1, 4),
                                 round(q3, 4), round(count * 1000 / ms), round(mib, 3)])
        label = {"plant": "Col-0", "fly": "Fly pair", "nematode": "Nematode pair"}.get(name, name.title())
        line = [label, *(f"{data[k][3] / 1e6:.4f}" for k in ("AGC", "GNC"))]
        line.append(f"{stats['32x50', 'cold', 'Old']:.2f}")
        for batch in ("32x50", "1000x500"):
            agc = min(stats[batch, "cold", t] for t in ("AGC", "AGC-p"))
            line.extend([f"{agc:.2f}", f"{stats[batch, 'cold', 'GNC']:.2f}"])
        line.append(f"{stats['1000x500', 'warm', 'GNC']:.2f}")
        tex.append(" & ".join(line) + r" \\")
    output = source.with_suffix(".csv") if source else BENCH / "ranges_summary.csv"
    with output.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("collection batch state tool bytes gnc_index_bytes build_s build_peak_MiB "
                         "median_ms q1_ms q3_ms intervals_per_s median_peak_MiB").split())
        writer.writerows(rows)
    with output.with_name(output.stem + "_sketch.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("collection method median_ms median_peak_MiB q1_ms q3_ms".split())
        writer.writerows(scans)
    if not source or args.parse:
        ref_parse = published("parse", "71758cb21d81f8747dd95022feb9956ab155d9e12519f6a71fc5ad9e3efc9657")
        ablation = json.loads(args.parse.read_text()) if source else ref_parse
        for name in CASES:
            row = ablation[name]
            if row["restored"] != report["results"][name]["fasta_sha256"] or not 0 < row["index"] < row["bytes"]:
                raise ValueError(f"{name} parse control")
    if not source or args.sizes:
        check_sizes(report, args.sizes)
    if current:
        tex.extend([r"\bottomrule", r"\end{tabular}"])
        (ROOT / "paper/tables/range_rows.tex").write_bytes(("\n".join(tex) + "\n").encode())


if __name__ == "__main__":
    main()
