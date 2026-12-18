"""Shared FASTA fixtures for the pinned indexed and cohort experiments."""
import hashlib
import random
from pathlib import Path


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def panel(seed, length, count, rate, sparse_dense=False):
    rng = random.Random(seed)
    root = "".join(rng.choices("ACGT", k=length))
    rows = [root]
    for i in range(1, count):
        density = .05 if sparse_dense and i == count - 1 else rate
        row = list(root)
        for pos in rng.sample(range(length), max(1, int(length * density))):
            row[pos] = rng.choice("ACGT".replace(row[pos], ""))
        rows.append("".join(row))
    return rows


def writefa(path, rows):
    path.write_text("".join(f">S{i}\n{row}\n" for i, row in enumerate(rows)), newline="\n")
