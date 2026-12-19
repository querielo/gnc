"""Verify complete assembly and toad runs before generating archive sizes."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from benchmark_independent import SPECIALISTS, sha

BENCH = Path(__file__).resolve().parents[1]


def checked_sizes(previous, batch=None):
    if batch is None:
        batch = json.loads((BENCH / "assemblies.json").read_text())
    elif batch["audit"]["source"] != sha(BENCH.parent / "src/gnc.cpp"):
        raise ValueError("Restore the assembly benchmark source before measuring")
    audit = batch["audit"]
    if (audit["driver"] != sha(BENCH / "scripts/audit_native.py")
            or audit["results"].keys() != previous["results"].keys()
            or {k: len(v["files"]) for k, v in audit["collections"].items()} != {"plant": 3, "yeast": 30}):
        raise ValueError("Check current source and input identities")
    for name, run in audit["results"].items():
        old = previous["results"][name]
        original = next(t for t in old["trials"] if t["method"] == "gnc")
        if run["restored"] != old["fasta_sha256"] or run["bytes"] <= 0:
            raise ValueError((name, "native audit failed"))
        if audit["binary"] == previous["binaries"]["gnc"] and run["sha256"] != original["sha256"]:
            raise ValueError((name, "archive changed"))

    binaries = previous["binaries"] | {"gnc-before": previous["binaries"]["gnc-prior"], "gnc": audit["binary"]}
    order = batch["order"]
    if (order["driver"] != sha(BENCH / "scripts/benchmark_order.py")
            or any(binaries[k] != h for k, h in order["binaries"].items())
            or len(order["orders"]) != 27
            or len({o["fasta_sha256"] for o in order["orders"]}) != 27):
        raise ValueError("Check cyclic-order comparison")
    for i, record in enumerate(order["orders"]):
        runs = record["results"]
        if (record["first"] != i or set(runs) != {"gnc", "gnc-before", "mbgc-1", "mbgc-3"}
                or any(r["restored"] != record["fasta_sha256"] for r in runs.values())):
            raise ValueError(("Rotation failed", i))
    if order["orders"][0]["fasta_sha256"] != previous["results"]["toad-mt"]["fasta_sha256"]:
        raise ValueError("Original order changed")
    inputs, groups, archives = {}, {}, {}
    for batch_name, report in batch["runs"].items():
        if (report["driver"] != sha(BENCH / "scripts/benchmark_large.py")
                or any(binaries[k] != h for k, h in report["binaries"].items())):
            raise ValueError((batch_name, "build mismatch"))
        for name, data in report["results"].items():
            digest = data["fasta_sha256"]
            if digest != inputs.setdefault(name, digest):
                raise ValueError((name, "input changed between batches"))
            for run in data["trials"]:
                if run["restored"] != digest:
                    raise ValueError((name, "round trip failed"))
                groups.setdefault((name, run["tool"]), []).append(run)

    if inputs["toad"] != previous["results"]["toad-mt"]["fasta_sha256"]:
        raise ValueError("Toad input changed")
    sizes, summary = {}, []
    for name in ("toad", "plant", "yeast"):
        sizes[name] = {}
        for tool in ("gnc-before", "gnc", *SPECIALISTS):
            trials = groups.pop((name, tool), [])
            expected = 3 if name == "toad" else 2 if tool.startswith("gnc") else 1
            if len(trials) != expected:
                raise ValueError((name, tool, "run count"))
            if tool.startswith("gnc") and len({t["sha256"] for t in trials}) != 1:
                raise ValueError((name, tool, "GNC archive changed"))
            if tool.startswith("gnc"):
                key = (name, tool) if name == "toad" else name
                if archives.setdefault(key, trials[0]["sha256"]) != trials[0]["sha256"]:
                    raise ValueError((name, "assembly archive mismatch"))
            size = int(median(t["bytes"] for t in trials))
            sizes[name][tool] = size
            costs = [median(t[op][i] for t in trials) for op in ("encode", "decode") for i in (0, 1)]
            summary.append([name, tool, expected, size, *(round(x, 4) for x in costs)])
    first = order["orders"][0]["results"]
    if (groups or any(archives["toad", k] != first[k]["sha256"] for k in ("gnc", "gnc-before"))
            or archives["toad", "gnc"] != audit["results"]["toad-mt"]["sha256"]
            or archives["toad", "gnc-before"] != previous["results"]["toad-mt"]["trials"][0]["sha256"]):
        raise ValueError("Unexpected run or inconsistent audit")
    with (BENCH / "assemblies_summary.csv").open("w", newline="") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow("input tool runs bytes encode_ms encode_rss_kib decode_ms decode_rss_kib".split())
        table.writerows(summary)
    return sizes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    audit = json.loads((folder / "all.json").read_text())
    order = json.loads((folder / "order.json").read_text())
    batches = {name: json.loads((folder / (name + ".json")).read_text())
               for name in ("paired", "special", "toad")}
    batch = dict(audit=audit, runs=batches, order=order)
    checked_sizes(json.loads((BENCH / "independent.json").read_text()), batch)
    (BENCH / "assemblies.json").write_text(json.dumps(batch, separators=(",", ":")) + "\n",
                                          newline="\n")
