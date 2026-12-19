#!/usr/bin/env python3
"""Exercise the optional benchmark adapter on repeated, missing and short rows."""
import contextlib
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

from benchmark_indexed import TOOLS, order, writefa


def main():
    for n in (2, 4, 6):
        orders = [order(range(n), i) for i in range(n)]
        assert all(len(set(col)) == n for col in zip(*orders))
        assert len({pair for row in orders for pair in zip(row, row[1:])}) == n * (n - 1)
    rng = random.Random(779)
    with tempfile.TemporaryDirectory() as tmp:
        for tool in TOOLS:
            shutil.copy2(tool, tmp)
        with contextlib.chdir(tmp):
            for n in (11, 21, 2000, 10000):
                random_row = "".join(rng.choices("ACGT", k=n))
                rows = ["N"*n, "A"*n, random_row, (random_row[:200] * (n//200+1))[:n],
                        "A"*(n//2) + random_row[n//2:]]
                writefa(Path("panel.fa"), rows)
                call = subprocess.check_output
                call(["./gnc", "c", "--aligned", "panel.fa", "test.gnc"])
                call(["./decoded_oracle", "sketch", "panel.fa", "expected", "21", "1000"])
                expected = Path("expected").read_bytes()
                for mode in ("gnc", "decoded", "partition"):
                    assert call(["./indexed_sketch", mode, "test.gnc"]) == expected
                for mode, encoder in (("zstd", "pack"), ("xor", "pack-xor")):
                    call(["./indexed_sketch", encoder, "panel.fa", "data"])
                    assert call(["./indexed_sketch", "read-"+mode, "data"]) == "".join(rows).encode()
                    assert call(["./indexed_sketch", mode, "data"]) == expected
    print("Archive controls, partition fallback and trial order passed")


if __name__ == "__main__":
    main()
