"""Check automatic packing, old readers and the strict sketch boundary."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import tempfile
import sys

sys.dont_write_bytecode = True
from test_carrier_sketch import oracle


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin", required=True, type=Path)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    binary = args.bin.resolve()
    old = args.baseline.resolve() if args.baseline else binary
    strict = "--zero-decode"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(*cmd, exe=binary, error=None):
            p = subprocess.run([exe, *cmd], cwd=root, capture_output=True)
            if error is None:
                assert not p.returncode, (cmd, p.stderr[:300])
            else:
                assert p.returncode and error in p.stderr, (cmd, p.stderr[:300])
            return p.stdout

        rng = random.Random(101)
        seq = "".join(rng.choices("ACGT", k=310001))
        rev = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        files = {"a.fa": (">one x\r\n" + seq[:43].lower() + "\r\n" + seq[43:] + "\r\n").encode(),
                 "b.fa": (">rev\n" + rev[:123456] + "N" + rev[123457:] + "\n>tiny\nACG").encode()}
        for name, data in files.items():
            (root / name).write_bytes(data)
        (root / "list").write_text("a.fa\nb.fa\n")
        run("pack", *files, "new")
        run("verify", "new")
        if args.baseline:
            # Old optional prefixes are ignored. Both versions decode new files.
            run("pack", *files, "legacy_index", exe=old)
            assert json.loads(run("sketch", "legacy_index"))["sketches"] == json.loads(
                run("sketch", "new"))["sketches"]
        run("unpack", "new", "restored")
        run("df", "new", "older", exe=old)
        for folder in ("restored", "older"):
            for name, data in files.items():
                assert (root / folder / name).read_bytes() == data
        run("cf", "-I", "list", "bare", exe=old)
        # The v1 header has zero feature bits, CRC flag and no extensions.
        assert (root / "new").read_bytes()[7:10] == bytes([0, 1, 0])
        for opts in ([], ["-s", "1"], ["-k", "17"], ["-s", "1501"], ["-k", "31"]):
            expected = json.loads(run("sketch", "bare", *opts, exe=old))["sketches"]
            assert json.loads(run("sketch", "bare", *opts))["sketches"] == expected
            doc = json.loads(run("sketch", "new", *opts))
            assert doc["sketches"] == expected and doc["zero_sequence_decode"]
            assert doc["sketch_strategy"] == "packed_scan"
            assert json.loads(run("sketch", strict, "new", *opts)) == doc
        for arc, extra in (("bare", []), ("new", [strict])):
            run("compare", arc, arc, "-s", "25", "--out", arc + ".tsv", *extra)
        assert (root / "bare.tsv").read_bytes() == (root / "new.tsv").read_bytes()

        for op in ("check", "verify", "unpack"):
            run(op, strict, "new", error=b"--zero-decode forbids")

        bad = root / "bad"
        data = bytearray((root / "new").read_bytes())
        data[-1] ^= 1
        bad.write_bytes(data)
        run("sketch", strict, bad, error=b"CRC")
        rows = [seq[:2200], "N" + rev[-2200:] + "N", "ACGT" * 300 + "NNn" + seq[:200],
                seq[20:470] + "N" + seq[471:1200], seq[:2200]]
        (root / "mixed.fa").write_text("".join(f">r{i}\n{r}\n" for i, r in enumerate(rows)))
        run("pack", "mixed.fa", "mixed")
        (root / "files").write_text("mixed.fa\n")
        run("cf", "-I", "files", "other", exe=old)
        for k, s in ((1, 1), (7, 9999), (21, 1001), (31, 123), (32, 75), (65, 17), (201, 4), (2500, 1)):
            doc = json.loads(run("sketch", strict, "mixed", "-k", str(k), "-s", str(s)))
            assert [r["hashes"] for r in doc["sketches"]] == [oracle(r.upper(), k, s) for r in rows], k
        (root / "bed").write_text("r0\t7\t150\tx\t0\t-\n")
        for op, args in (("bed", ["bed", "--all"]), ("slice", ["2", "39", "1210"]),
                         ("faidx", ["@1:4-1999"]), ("search", ["ACG", "-d", "1"]),
                         ("gfa", ["--with-seq"]), ("vcf", []), ("consensus", []),
                         ("window", ["--with-gc"])):
            opts = ["--allow-unverified-alignment"] if op in ("gfa", "vcf", "consensus", "window") else []
            expected = run(op, "other", *args, *opts, exe=old)
            actual = run(op, strict, "mixed", *args, *opts)
            if op == "search":
                assert json.loads(actual)["zero_sequence_decode"]
                for key in ("total_occurrences", "hits"):
                    assert json.loads(actual)[key] == json.loads(expected)[key]
            else:
                assert actual == expected, op
        (root / "q.fa").write_text(">q1\nACG\n>q2\nTTT\n")
        for op, args in (("qbench", ["q.fa", "1"]), ("search", ["-Q", "q.fa"])):
            before = json.loads(run(op, "other", *args, exe=old))
            after = json.loads(run(op, strict, "mixed", *args))
            key = "results" if op == "search" else "total_occ"
            assert before[key] == after[key]
        run("subset", strict, "mixed", "2,1,2,3", "selected")
        run("verify", "selected")
        run("sketch", strict, "selected", "-k", "37")
        run("d", "selected", "selected.fa", exe=old)
        parts = (root / "selected.fa").read_text().split(">")[1:]
        assert ["".join(r.splitlines()[1:]) for r in parts] == [rows[i].upper() for i in (2,1,2,3)]

        panel = "".join(f">r{i}\n{seq[:4096]}\n" for i in range(32))
        (root / "rows").write_bytes(panel.encode())
        run("pack", "rows", "auto")
        run("unpack", "auto", "out")
        assert (root / "out/rows").read_bytes() == panel.encode()
        run("sketch", strict, "auto", "-k", "9")
        assert json.loads(run("compare", strict, "auto", "mixed", "-k", "64"))["zero_sequence_decode"]
        run("c", "--aligned", "rows", "canonical")
        run("unpack", "canonical", "legacy")
        run("d", "canonical", "plain")
        assert (root / "legacy/sequences.fa").read_bytes() == (root / "plain").read_bytes()
        run("unpack", "canonical", "legacy", error=b"already exists")


if __name__ == "__main__":
    main()
