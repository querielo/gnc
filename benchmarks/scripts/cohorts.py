"""Reproduce the two public substitution datasets used by the file benchmark."""
import gzip

from benchmark_attack import sha

SOURCES = {
    "plants.txt": "0196c6902874af7fe8ab8fbb096c10b7fdef6d7208d55b1e96c8227de26c724e",
    "pt.gz": "68905aeddc600b80a5175463d8112874aaa6b6269c6398181dd7524743e1cfb7",
    "mt.gz": "bc0fa221867cb32dfe0244d4eaf95508c85969e1bfa12ac7358ba687cb1fec58",
    "dm.gz": "2fcace3b24c50300d8ced6ad8fb465ac51cb4820cc20ad6ff801aabd7046aa82",
    "dgrp.gz": "8933f87be5c78e93ab99d4ce8dbda806386a51f772d8e2e02ea36e633e2b260e",
}


def project(reference, sites, count):
    # Systematic sample in published column order. The first sampled row is the root.
    indexes = [i * count // 128 for i in range(128)]
    rows = [bytearray(reference) for _ in indexes]
    for pos, calls in sites.items():
        if not 0 <= pos < len(reference) or len(calls) != count:
            raise ValueError("Invalid call matrix")
        for row, i in zip(rows, indexes):
            row[pos] = calls[i]
    return [row.decode("ascii") for row in rows]


def datasets(folder, starts=(1000000, 2000000, 3000000)):
    for name, digest in SOURCES.items():
        if sha(folder / name) != digest:
            raise ValueError(f"Unexpected source file {name}")
    table = (folder / "plants.txt").read_bytes().splitlines()
    for label, file in (("chloroplast", "pt.gz"), ("mitochondria", "mt.gz")):
        with gzip.open(folder / file) as f:
            next(f)
            ref = b"".join(f.read().split()).upper()
        sites = {}
        for line in table[1:]:
            chrom, pos, *calls = line.split()
            if chrom.decode() == label:
                i = int(pos) - 1
                if i in sites or set(calls) - {b"A", b"C", b"G", b"T", b"N"}:
                    raise ValueError("Unexpected plant calls")
                sites[i] = b"".join(calls)
        yield label, project(ref, sites, 1135), {"sites": len(sites)}

    with gzip.open(folder / "dm.gz") as f:
        ref = f.read().split(b">chr2L\n")[1].split(b">")[0].replace(b"\n", b"").upper()
    width = 154478
    windows = {start: {} for start in starts}
    totals = dict.fromkeys(starts, 0)
    with gzip.open(folder / "dgrp.gz") as f:
        for line in f:
            if not line.startswith(b"2L\t"):
                continue
            _, pos, _, a, b, _, flag, _, fmt, *calls = line.split()
            i = int(pos) - 1
            start = i // 1000000 * 1000000
            if start not in windows or i - start >= width:
                continue
            totals[start] += 1
            if flag != b"PASS" or len(a) != 1 or len(b) != 1 or a not in b"ACGT" or b not in b"ACGT":
                continue
            if ref[i:i+1] != a or i-start in windows[start] or fmt != b"GT":
                raise ValueError(f"Unexpected fly site at {pos}")
            code = {b"0/0": a[0], b"1/1": b[0], b"./.": ord("N")}
            windows[start][i-start] = bytes(code[c] for c in calls)
    for start, sites in windows.items():
        if not sites:
            raise ValueError("No fly calls")
        yield f"fly-{start//1000000}", project(ref[start:start+width], sites, 205), {
            "sites": len(sites), "excluded": totals[start] - len(sites)}


def benchmark_inputs(folder):
    for name, rows, metadata in datasets(folder):
        for suffix, root in (("", 0), ("-swap", 64)):
            rows[0], rows[root] = rows[root], rows[0]
            yield name + suffix, rows, dict(metadata, root=root, distinct=len(set(rows)),
                                            missing=sum(r.count("N") for r in rows))
