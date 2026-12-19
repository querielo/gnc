"""Check the direct-query boundary and compare virtual records with plain bytes."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import tempfile


def packed_core(archive):
    """Read the actual codec independently of CLI strategy reporting."""
    with archive.open("rb") as source:
        def vint():
            value = shift = 0
            while True:
                b = source.read(1)[0]
                value |= (b & 127) << shift
                if b < 128:
                    return value
                shift += 7

        source.read(7)
        vint()
        vint()
        source.seek(vint(), 1)
        vint()
        if source.read(5)[4] == 3:
            source.read(1)
            vint()
            size = vint()
            vint()
            source.seek(size + 5, 1)
        for _ in range(5):
            vint()
        return source.read(1) == b"\x03"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin", required=True, type=Path)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    binary = args.bin.resolve()
    baseline = args.baseline.resolve() if args.baseline else binary
    counts = dict(direct=0, refused=0, compared=0, archives=0)

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(*cmd, exe=binary, refuse=False):
            p = subprocess.run([exe, *cmd], cwd=root, capture_output=True)
            if refuse:
                assert p.returncode and b"--zero-decode forbids" in p.stderr, (cmd, p.stderr[:300])
                counts["refused"] += 1
            else:
                assert not p.returncode, (cmd, p.stderr[:300])
            return p.stdout

        def stable(raw):
            try:
                doc = json.loads(raw)
            except ValueError:
                return raw
            return {k: v for k, v in doc.items() if not k.endswith("_ms")
                    and k not in ("zero_sequence_decode", "sketch_strategy")}

        def check(cmd, *extra, direct=True):
            plain = [cmd, "a.gnc", *extra]
            expected = run(*plain, exe=baseline)
            actual = run(*plain)
            assert stable(actual) == stable(expected), (plain, actual[:300], expected[:300])
            if cmd in ("search", "sketch", "compare", "pcr"):
                assert json.loads(actual)["zero_sequence_decode"] == direct
            counts["compared"] += 1
            guarded = run(cmd, "--zero-decode", *plain[1:], refuse=not direct)
            if direct:
                assert stable(guarded) == stable(actual), (cmd, guarded[:300], actual[:300])
                counts["direct"] += 1
            return actual

        def encode(mode, *opts):
            out = root / "a.gnc"
            cmd = [mode, *opts, *(["-I", "list"] if mode == "cf" else ["input.fa"]), out.name]
            run(*cmd, exe=baseline)
            before = out.read_bytes()
            out.unlink()
            run(*cmd)
            assert before == out.read_bytes(), cmd
            counts["archives"] += 1

        rng = random.Random(420)
        seq = "N" + "".join(rng.choices("ACGT", k=4095))
        rows = []
        for _ in range(32):
            row = list(seq)
            for j in rng.sample(range(len(seq)), 12):
                row[j] = rng.choice("ACGTN")
            rows.append("".join(row))
        (root / "list").write_text("input.fa\n")
        (root / "q.fa").write_text(">q\nAA\n>q2\nTTT\n")
        (root / "r.bed").write_text("r\t7\t2000\tx\t0\t-\n")
        fasta = root / "input.fa"

        def write(records):
            fasta.write_bytes("".join(f">r{i} name\r\n{s}\r\n" for i, s in enumerate(records)).encode())

        write(rows)
        for native in (False, True):
            for panel in (True, False):
                encode("cf" if native else "c", "--max",
                       *([] if panel and native else ["--aligned" if panel else "--no-panel"]))
                opts = ["--allow-unverified-alignment"] if native and panel else []
                direct = panel or packed_core(root / "a.gnc")
                for op in ("list", "qc", "faidx", "pangenome"):
                    check(op)
                for op in ("stats", "dist", "ani", "coverage", "sfs", "window", "tree",
                           "cluster", "paf", "gfa", "ld"):
                    check(op, *opts)
                check("regions", "--type", "conserved", *opts)
                check("fst", "--pop1", "0,1", "--pop2", "2,3", *opts)
                check("markers", "--group", "0,1", *opts)
                check("gwas", "--cases", "0,1", "--controls", "2,3", *opts)
                for op, extra in (("vcf", []), ("consensus", []), ("window", ["--with-gc"]),
                                  ("gfa", ["--with-seq"])):
                    check(op, *extra, *opts, direct=direct)
                check("sketch", "-k", "9", "-s", "32", direct=direct)
                check("compare", "a.gnc", direct=direct)
                check("slice", "1", "2", "101", direct=direct)
                check("faidx", "@1:3-101", direct=direct)
                check("bed", "r.bed", "--all", direct=direct)
                check("search", "AA", direct=direct)
                check("search", "-Q", "q.fa", "-d", "1", direct=direct)
                check("qbench", "q.fa", "1", direct=direct)
                run("verify", "--zero-decode", "a.gnc", refuse=True)
                # Rebase on a changed row. Check order, duplicates, mask word
                # boundaries and inherited alignment trust independently.
                if panel:
                    for keep in ([7, 0, 7, 6], [3, 3], [i % 32 for i in range(1024)]):
                        selection = ",".join(map(str, keep))
                        run("subset", "--zero-decode", "a.gnc", selection, "part.gnc")
                        status = json.loads(run("verify", "part.gnc"))["alignment_status"]
                        assert status == ("positional_unverified" if native else "user_asserted_msa")
                        run("d", "part.gnc", "part.fa")
                        got = (root / "part.fa").read_text().split(">")[1:]
                        assert ["".join(r.splitlines()[1:]) for r in got] == [rows[i] for i in keep]
                        if not native:
                            run("subset", "a.gnc", selection, "old.gnc", exe=baseline)
                            assert (root / "part.gnc").read_bytes() == (root / "old.gnc").read_bytes()
                    for selection in ("0", ",".join(["0"] * 1025)):
                        run("subset", "--zero-decode", "a.gnc", selection, "blocked.gnc", refuse=True)
                elif not direct:
                    run("subset", "--zero-decode", "a.gnc", "1,0", "blocked.gnc", refuse=True)
                assert not (root / "blocked.gnc").exists()
                if native:
                    run("df", "a.gnc", "out")
                    assert (root / "out" / "input.fa").read_bytes() == fasta.read_bytes()
                    (root / "out" / "input.fa").unlink()
                    (root / "out").rmdir()

        # Entropy-coded literals still need expansion. Use a skewed alphabet
        # so the ordinary encoder actually chooses an entropy codec.
        write(["".join(rng.choices("ACGT", weights=(9, 2, 1, 1), k=30000))])
        encode("c", "--no-panel")
        assert not packed_core(root / "a.gnc")
        check("sketch", direct=False)
        check("slice", "0", "7", "99", direct=False)
        check("search", "AAA", direct=False)
        run("compare", "--zero-decode", "a.gnc", "a.gnc", refuse=True)
        run("subset", "--zero-decode", "a.gnc", "0", "blocked.gnc", refuse=True)

        # Repeated, reverse, edited and transitive spans, including exceptions.
        first = seq + seq + "ATC" * 5703 + "N" * 601
        other = "".join(rng.choices("ACGT", k=2037))
        second = other + first[87:1697] + "N" + first
        third = second.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        rows = [first, second, third, third[:708] + "G" + third[709:], second]
        for opts in ([], ["--index"], ["--max"]):
            write(rows)
            encode("c", "--no-panel", *opts)
            direct = packed_core(root / "a.gnc")
            for i, row in enumerate(rows):
                for left, right in ((0, len(row)), (100, 377), (3621, 9725), (72, 10)):
                    raw = check("slice", str(i), str(left), str(right), direct=direct)
                    assert raw.decode().splitlines()[1] == row[left:right]
                raw = check("faidx", f"@{i}:77-2940", direct=direct)
                assert "".join(raw.decode().splitlines()[1:]) == row[76:2940]
            check("search", "AAA", "-d", "1", direct=direct)
            check("search", "NAT", "--search-policy", "iupac", direct=direct)
            check("sketch", "-k", "9", "-s", "100", direct=direct)
            # Rolling k-mers must survive every block boundary, including
            # reverse-oriented copies and tandem motifs.
            src = root / "plain.fa"
            run("d", "a.gnc", src.name)
            assert ["".join(r.splitlines()[1:]) for r in src.read_text().split(">")[1:]] == rows
            for i, row in enumerate(rows):
                raw = run("slice", "a.gnc", str(i), "16367", "16413")
                assert raw.decode().splitlines()[1] == row[16367:16413]
            check("bed", "r.bed", "--all", direct=direct)
            check("gfa", "--with-seq", direct=direct)
            run("subset", "a.gnc", "3,1,3", "sub.gnc")
            run("d", "sub.gnc", "sub.fa")
            got = (root / "sub.fa").read_text().split(">")
            assert ["".join(r.splitlines()[1:]) for r in got[1:]] == [rows[i] for i in (3, 1, 3)]
    print(counts)


if __name__ == "__main__":
    main()
