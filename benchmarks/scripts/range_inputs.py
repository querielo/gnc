"""Pinned inputs for the matched interval comparison."""
import zlib

from benchmark_large import prepare, sha
from benchmark_stream import inputs

PAIRS = {"fly": ("droYak2", "droEre1"), "nematode": ("cb3", "caeRem3")}
PREFIX = {
    "cb3": "0534230b54392c8ac794f30c6952bc118f1dbcea056d08df22c8887d3153deee",
    "droYak2": "01737da318ecc619717ee72417fb16235dbd3cd59e64f2790d8e8204fb8f3964",
    "droEre1": "26737396c5e788e3c5441ed58988a9af1bbf2ebb118859947175cbf84fbc0195",
    "caeRem3": "2966df5a8541e436163de84f0e5c3d01bbdfed569640972d1d538c012633c95b",
}


def prefixes(folder, name):
    for accession in PAIRS[name]:
        path = folder / (accession + ".prefix.gz")
        if sha(path) != PREFIX[accession]:
            raise ValueError(accession)
        yield zlib.decompressobj(31).decompress(path.read_bytes())


def fixture(folder, name, work):
    if name not in PAIRS and name != "worm":
        return prepare(folder, name, work)
    files = prefixes(folder, name) if name in PAIRS else inputs(name, folder, folder, folder)
    lengths, samples = [], []
    src = work / "in.fa"
    with src.open("wb") as out:
        for i, fasta in enumerate(files):
            sample = f"sample{i:02}.fa"
            samples.append(sample)
            remaining = 5_000_000 if name in PAIRS else len(fasta)
            with (work / sample).open("wb") as part:
                for record in fasta.split(b">")[1:]:
                    seq = b"".join(record.splitlines()[1:]).upper()[:remaining]
                    if not seq or seq.translate(None, b"ACGTN"):
                        raise ValueError(name)
                    data = f">S{len(lengths)}\n".encode() + seq + b"\n"
                    part.write(data)
                    out.write(data)
                    lengths.append(len(seq))
                    remaining -= len(seq)
                    if not remaining:
                        break
            if name in PAIRS and remaining:
                raise ValueError("short assembly prefix")
    return samples, dict(fasta_sha256=sha(src), input_bytes=src.stat().st_size,
                         records=len(lengths), bases=sum(lengths), longest=max(lengths))
