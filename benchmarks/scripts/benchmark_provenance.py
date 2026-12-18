"""Independent coordinate checks on multiple roots and published alignment columns."""
import argparse
import csv
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

from benchmark_mapping_truth import DNA, C, mutate, rngdna, sha
from benchmark_specialists import timed, writefa

SOURCES = {
    "poales": ("FileS1_Poales3_alignment_2022_11_29.fasta",
               "fb59e9d8a40300b06fa9d2ae4970dcb75bff14ce8fd6122ae3ef999656d94c35"),
    "armadillo": ("Concatenated_mitochondrial_genes.fasta",
                  "957cf99302cdd7862bd40825414a0b4045f63545b4c2c12a8d40de05eb619dfd"),
    "lichen": ("Alignment_ITS_SSU.fas",
               "d73e8b81a55dde3c8c288757c84214582bacc87c112bf372ff8d293590630b3b"),
    "monkeyflower": ("Final_TR_combined_aligned_CORE_12052023.fas",
                     "dfb42b3eabd0b218c2e477e11943052f218e6c8cea25d1ed7f6ecf0b12dc859b"),
}
RATES = (5, 12, 20, 25, 30, 35)
TOOLS = ("gnc-prior", "gnc")


def planted(seed):
    rng = random.Random(seed)
    root = rngdna(rng, rng.randint(20000, 50000))
    rows, truth, labels = [root], [], []
    for rate in RATES:
        for strand in (1, -1):
            start = rng.randrange(1000)
            end = len(root) - rng.randrange(1000)
            seq = mutate(rng, root[start:end], rate / 100)
            coords = list(range(start, end))
            if strand < 0:
                coords.reverse()
                seq = seq.translate(C)[::-1]
            rows.append(seq)
            truth.append((strand, coords))
            labels.append(str(rate))
    seq = mutate(rng, root, .25)
    middle = len(root) // 2
    rows.append(seq[:middle] + rngdna(rng, 200) + seq[middle+100:])
    truth.append((1, list(range(middle)) + [None] * 200 + list(range(middle+100, len(root)))))
    labels.append("indel25")
    if seed >= 91013:
        # Additional locked test with variable breakpoints and both strands.
        pos = rng.randrange(len(root)//4, 3*len(root)//4)
        delete = rng.randint(1, 600)
        insert = rng.randint(1, 600)
        sample = seq[:pos] + rngdna(rng, insert) + seq[pos+delete:]
        coords = list(range(pos)) + [None] * insert + list(range(pos+delete, len(root)))
        strand = 1 if seed % 2 else -1
        rows.append(sample if strand > 0 else sample.translate(C)[::-1])
        truth.append((strand, coords[::strand]))
        labels.append("variable25")
    rows.append(rngdna(rng, len(root)))
    truth.append((1, [None] * len(root)))
    labels.append("unrelated")
    return rows, truth, labels


def published(path, name):
    aligned = ["".join("".join(s.splitlines()[1:]).split()).upper()
               for s in path.read_text().split(">")[1:]]
    if len(set(map(len, aligned))) != 1:
        raise ValueError("unequal alignment widths")
    def clean(s):
        return "".join(x if x in DNA else "N" for x in s if x != "-")
    rows = list(map(clean, aligned))
    columns = [i for i, x in enumerate(aligned[0]) if x != "-"]
    root = {col: i for i, col in enumerate(columns) if aligned[0][col] in DNA}
    truth = [(1, [root.get(col) if x in DNA else None for col, x in enumerate(s) if x != "-"])
             for s in aligned[1:]]
    return rows, truth, [name] * len(truth)


def score(path, rows, truth, labels):
    seen = [0] * len(rows)
    stats = [dict(group=label, strand=strand, expected=sum(p is not None for p in coords),
                  reported=0, correct=0) for label, (strand, coords) in zip(labels, truth)]
    with path.open() as stream:
        for part in csv.DictReader(stream, delimiter="\t"):
            i, lo, hi = (int(part[key]) for key in ("record_idx", "out_start", "out_end"))
            if lo != seen[i] or hi <= lo:
                raise ValueError("incomplete projection")
            seen[i] = hi
            if i == 0 or part["root_first"] == "NA":
                continue
            start, step, strand, mask = (int(part[k]) for k in ("root_first", "step", "strand", "xor_mask"))
            wanted, coords = truth[i-1]
            item = stats[i-1]
            for j in range(lo, hi):
                p = start + (j - lo) * step
                if not 0 <= p < len(rows[0]):
                    raise ValueError("root offset")
                base = rows[0][p]
                if base in DNA:
                    base = DNA[DNA.index(base) ^ mask ^ (3 if strand < 0 else 0)]
                if base != rows[i][j]:
                    raise ValueError("incorrect symbol")
                if base in DNA:
                    item["reported"] += 1
                    item["correct"] += int(strand == wanted and coords[j] == p)
    if seen != list(map(len, rows)):
        raise ValueError("incomplete rows")
    return stats


def benchmark(case, fixture, original, order):
    rows, truth, labels = fixture
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        work = Path(tmp)
        writefa(work / "in.fa", rows)
        digest = sha(work / "in.fa")
        result = dict(input=digest, records=len(rows), builds={})
        for tool in order:
            archive = tool + ".gnc"
            enc = timed(work, f"{tool} pack --index in.fa {archive}")
            dec = timed(work, f"{tool} unpack {archive} {tool}")
            if sha(work / tool / "in.fa") != digest:
                raise ValueError("recovery failed")
            cost = timed(work, f"{tool} coverage --zero-decode {archive} --provenance map.tsv", "coverage")
            result["builds"][tool] = dict(encode=enc, decode=dec, coverage=cost, bytes=(work / archive).stat().st_size,
                                          archive=sha(work / archive), restored=sha(work / tool / "in.fa"),
                                          rows=score(work / "map.tsv", rows, truth, labels))
        if original:
            shutil.copyfile(original, work / "original.fa")
            subprocess.run(["gnc", "pack", "--index", "original.fa", "original.gnc"], cwd=work, check=True)
            subprocess.run(["gnc", "unpack", "original.gnc", "restored"], cwd=work, check=True)
            result["original"] = sha(work / "restored/original.fa")
            if result["original"] != sha(original):
                raise ValueError("original file changed")
        print(case, [result["builds"][t]["bytes"] for t in TOOLS], flush=True)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(driver=sha(__file__), binaries={t: sha(shutil.which(t)) for t in TOOLS}, results={})
    for i in range(24):
        case = f"root-{i}"
        report["results"][case] = benchmark(case, planted(91001+i), None, TOOLS if i % 2 else TOOLS[::-1])
    for name, (file, digest) in SOURCES.items():
        path = args.folder / file
        if sha(path) != digest:
            raise ValueError(name)
        report["results"][name] = benchmark(name, published(path, name), path, TOOLS)
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
