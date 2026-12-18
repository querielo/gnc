#!/usr/bin/env python3
"""Independent canonical k-mer oracle, including duplicate deletion and N rescue."""
import argparse
import csv
import json
import itertools
import math
import random
import subprocess
import tempfile
import sys
from pathlib import Path

sys.dont_write_bytecode = True
from test_zero_decode import packed_core

MASK = (1 << 64) - 1
COMP = str.maketrans("ACGT", "TGCA")


def mix(x):
    x = (x + 0x9e3779b97f4a7c15) & MASK
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & MASK
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & MASK
    return x ^ (x >> 31)


def oracle(seq, k, s):
    if k < 1:
        return []
    hashes = set()
    for i in range(len(seq) - k + 1):
        word = seq[i:i+k]
        if set(word) - set("ACGT"):
            continue
        # Evaluate each polynomial from scratch, independently of the
        # two rolling cursors and modular inverse used by the reader.
        def value(text):
            v = 0
            for c in text:
                v = (v * (4 if k <= 31 else 0x9e3779b97f4a7c15) + "ACGT".index(c)) & MASK
            return v
        hashes.add(mix(min(value(word), value(word.translate(COMP)[::-1]))))
    return sorted(hashes)[:s]


def run(binary, *args):
    return subprocess.check_output([binary, *map(str, args)], text=True)


def compress(binary, tmp, label, seqs):
    fa, arc = tmp / (label + ".fa"), tmp / (label + ".gnc")
    fa.write_text("".join(f">S{i}\n{x}\n" for i, x in enumerate(seqs)))
    args = ["c", "--max"]
    run(binary, *args, fa, arc)
    return arc


def test_planner(binary, tmp):
    # The first three windows have ranks 3, 2, 1. Removing them makes rank
    # seven indispensable for s=4, even though no new valid keys appear.
    root = "CTGAAGCGCAAACA"
    missing = "NNN" + root[3:]
    assert oracle(missing, 5, 4) == oracle(root, 5, 10)[3:7]
    rng = random.Random(46399)
    cases = [([root, missing], 5, 4)]
    for _ in range(24):
        root = "".join(rng.choices("ACGTN", weights=[9, 9, 9, 9, 1], k=128))
        rows = [root]
        for count in (0, 1, 2, 3, 6, 12, 32):
            row = list(root)
            for i in rng.sample(range(len(root)), count):
                row[i] = rng.choice("ACGTN".replace(row[i], ""))
            rows.append("".join(row))
        cases.append((rows, rng.choice([1, 5, 11, 31]), rng.choice([1, 4, 17, 256])))

    for rows, k, s in cases:
        fa, arc = tmp / "planner.fa", tmp / "planner.gnc"
        fa.write_text("".join(f">S{i}\n{row}\n" for i, row in enumerate(rows)))
        run(binary, "c", "--aligned", fa, arc)
        got = json.loads(run(binary, "sketch", arc, "-k", k, "-s", s))
        assert [x["hashes"] for x in got["sketches"]] == [oracle(x, k, s) for x in rows]

        # Count changed windows by direct string comparison. Enumerate every
        # subset independently of the C++ interval scan and prefix ordering.
        n = len(rows[0])
        windows = n - k + 1
        counts = [sum(x[i:i+k] != rows[0][i:i+k] for i in range(windows))
                  for x in rows[1:] if x != rows[0]]
        scan = n * (1 + min(s, windows).bit_length())
        scores = []
        for t in range(len(counts) + 1):
            for subset in itertools.combinations(counts, t):
                cap = min(windows, s + max(subset, default=0))
                local = sum(d * (1 + 4 * (2*d).bit_length()) for d in subset)
                scores.append((n * (1 + cap.bit_length()) + local + (len(counts) - t) * scan, t))
        take = min(scores)[1]
        strategy = ("streaming_virtual" if not take else
                    "certified_prefix" if take == len(counts) else "hybrid_prefix_virtual")
        assert got["sketch_strategy"] == strategy, (counts, k, s, got["sketch_strategy"], strategy)


def test(binary):
    rng = random.Random(13579)
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        test_planner(binary, tmp)
        # Sparse repeated motifs, ambiguity, boundary changes, nearby changes,
        # distinct alternatives at one site, and carriers across two 64-bit words.
        root = list("ACGTTGCA" * 22 + "".join(rng.choices("ACGT", k=144)))
        root[33] = "N"
        root[-2] = "N"
        root = "".join(root)
        seqs = [root]
        for i in range(1, 130):
            seq = list(root)
            if i % 11:
                for p in (0, 1, 8, 33, 34, 64, len(root)-2, len(root)-1,
                          100 + i % 13):
                    seq[p] = "ACGTN"[(i+p) % 5]
            seqs.append("".join(seq))
        arc = compress(binary, tmp, "carrier", seqs)
        assert json.loads(run(binary, "stats", arc))["archive_mode"] == "aligned_carrier_panel"
        cases = [(1, 1), (2, 30), (5, 1), (7, 9), (21, 1000), (31, 17),
                 (0, 10), (32, 10), (21, 0)]
        for k, s in cases:
            got = json.loads(run(binary, "sketch", arc, "-k", k, "-s", s))
            assert got["zero_sequence_decode"] is True
            expected = [oracle(x,k,s) for x in seqs]
            assert [r["hashes"] for r in got["sketches"]] == expected, (k,s)
            assert all(r["num_hashes"] == len(h) for r,h in zip(got["sketches"],expected))
        # Deliberately unequal lengths select Mode 1; compare mixed and direct routes.
        other_seqs = [seqs[4] + "AC", seqs[67][:-3], "N"*51]
        other = compress(binary, tmp, "different", other_seqs)
        other_direct = packed_core(other)
        for right, right_seqs, direct in [(arc, seqs, True), (other, other_seqs, other_direct)]:
            k,s = 7,13
            out = tmp/"compare.tsv"
            meta = json.loads(run(binary,"compare",arc,right,"-k",k,"-s",s,"--out",out))
            assert meta["zero_sequence_decode"] is direct
            left_h = [set(oracle(x,k,s)) for x in seqs]
            right_h = [set(oracle(x,k,s)) for x in right_seqs]
            rows = list(csv.DictReader(out.open(),delimiter="\t"))
            assert len(rows) == len(left_h)*len(right_h)
            for cell, (a,b) in zip(rows, ((a,b) for a in left_h for b in right_h)):
                u=set(sorted(a|b)[:s]); shared=len(a&b&u)
                j=shared/len(u) if u else 0
                assert int(cell["shared_hashes"])==shared and int(cell["union_hashes"])==len(u)
                if not a or not b:
                    assert cell["defined"]=="0" and all(cell[x]=="NA" for x in ("jaccard","containment_1in2","containment_2in1","mash_distance","est_ani_pct"))
                    continue
                assert cell["defined"]=="1"
                assert abs(float(cell["jaccard"])-j)<1e-6
                assert abs(float(cell["containment_1in2"])-(len(a&b)/len(a) if a else 0))<1e-6
                assert abs(float(cell["containment_2in1"])-(len(a&b)/len(b) if b else 0))<1e-6
                distance=max(0,-math.log(2*j/(1+j))/k) if j else 1
                assert abs(float(cell["mash_distance"])-distance)<1e-6
        # Exercise genuinely truncated root prefix, including deletion of
        # low-ranked hashes and new hashes that precede the root cutoff.
        longroot="".join(rng.choices("ACGT",k=4096))
        sparse=[longroot]
        for j in range(1,17):
            t=list(longroot)
            for q in rng.sample(range(len(t)),j):
                t[q]=rng.choice("ACGTN".replace(t[q],""))
            sparse.append("".join(t))
        sparse_arc=compress(binary,tmp,"sparse_prefix",sparse)
        assert json.loads(run(binary,"stats",sparse_arc))["archive_mode"]=="aligned_carrier_panel"
        for k,s in [(7,1),(21,3),(31,20),(21,9999)]:
            v=json.loads(run(binary,"sketch",sparse_arc,"-k",k,"-s",s))
            assert [r["hashes"] for r in v["sketches"]]==[oracle(a,k,s) for a in sparse]
        # Identical panels preserve all duplicated root occurrences. All-N roots
        # and a short k test can have empty sketches; ensure root-only modes work.
        for label, inputs in [
            ("identical", ["AC"*400]*16),
            ("N_only", ["N"*400]*16),
            ("rescue", ["N"*400] + ["N"*100+"ACGT"+"N"*296]*15),
            ("short", ["ACGT"]*16),
        ]:
            x = compress(binary,tmp,label,inputs)
            for k,s in [(1,1),(4,10),(31,20)]:
                got=json.loads(run(binary,"sketch",x,"-k",k,"-s",s))
                assert [v["hashes"] for v in got["sketches"]]==[oracle(a,k,s) for a in inputs]
    print("Carrier-sketch oracle passed: 130 records, 9 parameter settings, both compare paths, edge panels.")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--bin",required=True)
    test(str(Path(p.parse_args().bin).resolve()))
