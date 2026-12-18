"""Cold page-cache sensitivity to reader, archive and request distribution."""
import argparse
import bisect
import itertools
import json
from pathlib import Path
import random
import tempfile

from benchmark_ranges import set_cache, sha, timed
from range_inputs import fixture


def run(work):
    methods = {"prior": ("gnc-prior", "old.gnc"), "compat": ("gnc", "old.gnc"),
               "indexed": ("gnc", "block.gnc")}
    rows = [line.split("\t") for line in (work / "in.fa.fai").read_text().splitlines()]
    # Weight records by valid starts rather than giving short contigs equal mass.
    ends = list(itertools.accumulate(max(0, int(r[1]) - 199) for r in rows))
    rng = random.Random(15241)
    results = {}
    for count in (8, 128, 2048):
        regions = []
        for _ in range(count):
            offset = rng.randrange(ends[-1])
            i = bisect.bisect_right(ends, offset)
            lo = offset - (ends[i - 1] if i else 0)
            regions.append(f"{rows[i][0]}:{lo+1}-{lo+200}\n")
        (work / "regions").write_text("".join(regions))
        timed(work, "samtools faidx -n 60 in.fa -r regions", "gold")
        case = results[count] = dict(gold=sha(work / "gold"), regions=sha(work / "regions"), runs=[])
        for order in itertools.permutations(methods):
            for name in order:
                tool, archive = methods[name]
                set_cache([work / archive], True)
                metrics = timed(work, f"{tool} faidx --zero-decode {archive} -r regions", "answer")
                digest = sha(work / "answer")
                if digest != case["gold"]:
                    raise ValueError((count, name))
                case["runs"].append([name, *metrics, digest])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = {}
    for name in ("plant", "yeast", "worm"):
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            fixture(args.folder, name, work)
            timed(work, "samtools faidx in.fa")
            timed(work, "gnc-prior pack --index in.fa old.gnc")
            timed(work, "gnc pack --index in.fa block.gnc")
            report[name] = run(work)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
