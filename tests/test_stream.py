"""Independent checks for direct record summaries, gaps and record-parallel sketches."""
import argparse
import json
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from test_carrier_sketch import oracle


def check_tables(binary, archive, records):
    result = {}
    for command in ("sizes", "composition", "gaps"):
        raw = subprocess.check_output([binary, command, archive, "--zero-decode"])
        result[command] = raw.decode().splitlines()
    counts = result["composition"]
    assert counts.pop(0) == "name\tlength\tA\tC\tG\tT\tN\tother\tGC_fraction"
    intervals = []
    i = 0
    for i, (name, seq) in enumerate(records, 1):
        assert result["sizes"][i-1] == f"{name}\t{len(seq)}"
        fields = counts[i-1].split("\t")
        assert fields[:2] == [name, str(len(seq))]
        actual = [seq.count(ch) for ch in b"ACGTN"]
        assert list(map(int, fields[2:8])) == actual + [len(seq)-sum(actual)]
        denom = sum(actual[:4])
        if denom:
            assert abs(float(fields[8]) - (actual[1]+actual[2])/denom) < 1e-6
        else:
            assert fields[8] == "NA"
        intervals.extend(f"{name}\t{m.start()}\t{m.end()}" for m in re.finditer(b"N+", seq))
    assert len(result["sizes"]) == len(counts) == i
    assert result["gaps"] == intervals
    return len(intervals)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin", required=True, type=Path)
    exe = parser.parse_args().bin.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        fa, arc = Path(tmp)/"seq.fa", Path(tmp)/"seq.gnc"
        rng = random.Random(351)
        root = "".join(rng.choices("ACGT", k=1500))
        changed = "NN" + root[2:-3] + "NNN"
        for cmd, rows in ((["c", "--aligned"], [root, changed] * 8),
                          (["pack"], [changed, "NNN", "acgNNtNRY", root, changed[::-1]])):
            fa.write_bytes("".join(f">S{i} example\n{r}\n" for i, r in enumerate(rows)).encode())
            subprocess.run([exe, *cmd, fa, arc], check=True)
            check_tables(exe, arc, ((f"S{i}", r.upper().encode()) for i, r in enumerate(rows)))
            for k, s in ((1, 2000), (17, 7), (31, 300), (38, 17)):
                raw = subprocess.check_output([exe, "sketch", arc, "--zero-decode", "-k", str(k), "-s", str(s)])
                assert [x["hashes"] for x in json.loads(raw)["sketches"]] == [
                    oracle(r.upper(), k, s) for r in rows]
        # Selection creates independent packed runs with no copy arena.
        subprocess.run([exe, "subset", arc, "2,1,2,0", Path(tmp)/"sub", "--zero-decode"], check=True)
        check_tables(exe, Path(tmp)/"sub", ((f"S{i}", rows[j].upper().encode())
                                            for i, j in enumerate((2, 1, 2, 0))))


if __name__ == "__main__":
    main()
