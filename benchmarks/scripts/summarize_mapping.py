"""Verify the labelled coordinates in three encodings and write the paired table."""
import csv

from summarize_reader import BENCH, ROOT, read


def validate(stem, binary, report):
    rows = report["results"]
    if report["binary_sha256"] != binary or len(rows) != 8 or len(report["per_record"]) != 32:
        raise ValueError(f"{stem} missing tests or wrong build")
    for row in rows:
        name = row["scenario"]
        records = [r for r in report["per_record"] if r["scenario"] == name]
        if [r["record"] for r in records] != list(range(1, row["records"])):
            raise ValueError(name)
        for key in records[0].keys() - {"scenario", "record"}:
            if row[key] != sum(r[key] for r in records):
                raise ValueError((name, key))
        if row["decoded_symbol_checks"] != row["reported_anchored"] + row["root_bp"]:
            raise ValueError((name, "symbol count"))
        for prefix, total, correct in (("mapping", "anchored", "coordinate_strand_correct"),
                                       ("unique", "unique", "unique_coordinate_strand_correct")):
            for metric, denominator in (("precision", "reported"), ("recall", "true")):
                if row[f"{prefix}_{metric}"] != row[correct] / row[f"{denominator}_{total}"]:
                    raise ValueError((name, metric))
    return rows


def check(stem, binary):
    rows = validate(stem, binary, read(stem))
    with (BENCH / f"{stem}.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main():
    binary = read("gaps")["binaries"]["gnc"]
    if binary != read("gap_whole")["binaries"]["gnc"]:
        raise ValueError("unmatched whole-assembly and coordinate builds")
    reports = [check(f"{mode}_truth", binary) for mode in ("mapping", "pack", "indexed")]
    tex = [r"\begin{tabular}{@{}lrrrrrr@{}}", r"\toprule",
           r"Scenario & Max P & Max R & Pack P & Pack R & Index P & Index R \\", r"\midrule"]
    for rows in zip(*reports):
        if len({(r["scenario"], r["input_sha256"], r["true_anchored"]) for r in rows}) != 1:
            raise ValueError("unmatched scenarios")
        name = rows[0]["scenario"].replace("_", " ").capitalize()
        values = [name.replace("Unique indel rc", "Indels and inversions")]
        for row in rows:
            values.extend(f"{100 * row[k]:.3f}" for k in ("mapping_precision", "mapping_recall"))
        tex.append(" & ".join(values) + r" \\")
    tex.extend([r"\bottomrule", r"\end{tabular}"])
    (ROOT / "paper/tables/mapping_rows.tex").write_bytes(("\n".join(tex) + "\n").encode())


if __name__ == "__main__":
    main()
