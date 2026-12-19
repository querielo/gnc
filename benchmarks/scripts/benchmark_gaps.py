"""Locked comparison of two indexed builds on hidden columns and planted gaps."""
import argparse
import json
from pathlib import Path
import random
import shutil
import tempfile
import zlib

from benchmark_provenance import C, DNA, SOURCES, TOOLS, benchmark, mutate, planted, published, sha

AXT = {
    "sheep-cow": ("oviAri3/vsBosTau8/oviAri3.bosTau8.net.axt.gz",
                  "49548deced6b7725bffa33315953f4faf03a0e534bd22aa4d90197d1f5004bba"),
    "macaque-baboon": ("rheMac10/vsPapAnu2/rheMac10.papAnu2.net.axt.gz",
                       "e672a6ca66b08301d863f98e9b5f3ce42e02d11658e4bd3d357e7a78724ce3ef"),
    "rabbit-guinea": ("oryCun2/vsCavPor3/oryCun2.cavPor3.net.axt.gz",
                      "fd113f9b26fab2b334c6126d5bd520c3c29673fa8a043d351ce30893a0f55d5b"),
    "mouse-rat": ("mm10/vsRn6/axtNet/chr19.mm10.rn6.net.axt.gz",
                  "1f8800f309f9969cb8d1d491fc3d1c46f37a4c1c360cd42336f716686aff77a1"),
    "chicken-finch": ("galGal4/vsTaeGut2/galGal4.taeGut2.net.axt.gz",
                      "ce8d0566588ff97147c510e8485a011cc9647556a6ef5850c12cde18c0da8f8e"),
    "dog-cat": ("canFam3/vsFelCat8/canFam3.felCat8.net.axt.gz",
                "7b4d5e3347ec5daf76b2162ee1220ac1bb930e4668a39aacc218a441b22cdc62"),
}
CHALLENGES = ((1, 25), (3, 25), (8, 25), (3, 30))


def gapped(seed, stress=False):
    rng = random.Random(seed)
    gc = rng.uniform(.3, .7)

    def dna(n):
        return "".join(rng.choices(DNA, [1-gc, gc, gc, 1-gc], k=n))

    root = dna(rng.randint(30000, 60000))
    rows, truth, labels = [root], [], []
    challenges = [(n, r, f"{n}gap-{r}") for n, r in CHALLENGES]
    if stress:
        challenges.extend((3, 25, name) for name in ("insertion", "deletion", "short"))
    for i, (count, rate, label) in enumerate(challenges):
        seq = mutate(rng, root, rate / 100)
        lo, hi = rng.randrange(501), len(root) - rng.randrange(501)
        coords = list(range(len(root)))
        # Disjoint breakpoints. Apply in descending order to retain source offsets.
        sites = rng.sample(range(lo + 1000, hi - 1000, 1000), count)
        for anchor in sorted(sites, reverse=True):
            p = anchor + rng.randrange(400)
            delete, insert = rng.randrange(601), rng.randrange(601)
            if label == "insertion":
                delete, insert = 0, max(1, insert)
            elif label == "deletion":
                delete, insert = max(1, delete), 0
            elif label == "short":
                delete, insert = rng.randint(1, 32), rng.randint(1, 32)
            seq = seq[:p] + dna(insert) + seq[p + delete:]
            coords[p:p + delete] = [None] * insert
        end = len(seq) - (len(root) - hi)
        seq = seq[lo:end]
        strand = 1 if (seed+i) % 2 else -1
        rows.append(seq if strand == 1 else seq.translate(C)[::-1])
        truth.append((strand, coords[lo:end][::strand]))
        labels.append(label)
    rows.append(dna(len(root)))
    truth.append((1, [None] * len(root)))
    return rows, truth, [*labels, "unrelated"]


def windows(path, name):
    lines = iter(zlib.decompressobj(31).decompress(path.read_bytes()).splitlines())
    target, query = [], []
    width = 0
    for line in lines:
        if not line or line.startswith(b"#"):
            continue
        a, b = next(lines), next(lines)
        if len(line.split()) != 9 or len(a) != len(b):
            raise ValueError(f"{name} malformed AXT block")
        target.append(a)
        query.append(b)
        width += len(a)
        if width >= 1_000_000:
            break
    if width < 1_000_000:
        raise ValueError("short prefix")
    a, b = b"".join(target), b"".join(query)
    with tempfile.TemporaryDirectory() as tmp:
        fa = Path(tmp) / "aligned.fa"
        for start in range(0, 1_000_000, 100_000):
            stop = start + 100_000
            fa.write_bytes(b">A\n" + a[start:stop] + b"\n>B\n" + b[start:stop] + b"\n")
            yield published(fa, name)


def cases(folder):
    for i in range(12):
        yield f"repeat-{i}", planted(91013+i), None
    for name, (file, digest) in SOURCES.items():
        path = folder / file
        if sha(path) != digest:
            raise ValueError(name)
        yield name, published(path, name), path
    for i in range(24):
        yield f"pilot-{i}", gapped(130001+i), None
    for i in range(32):
        yield f"held-{i}", gapped(230001+i, True), None
    for name, (url, digest) in AXT.items():
        path = folder / (Path(url).name + ".prefix")
        if sha(path) != digest:
            raise ValueError(name)
        for i, fixture in enumerate(windows(path, name)):
            yield f"{name}-{i}", fixture, None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(driver=sha(__file__), binaries={t: sha(shutil.which(t)) for t in TOOLS}, results={})
    for i, (name, fixture, original) in enumerate(cases(args.folder)):
        report["results"][name] = benchmark(name, fixture, original, TOOLS if i % 2 else TOOLS[::-1])
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
