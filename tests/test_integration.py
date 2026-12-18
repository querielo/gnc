"""Test the FASTA handoff, strict command line and both Python backends."""
import argparse
import copy
import gzip
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import pygnc


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin", type=Path, required=True)
    parser.add_argument("--lib", type=Path)
    parser.add_argument("--external", action="store_true")
    args = parser.parse_args()
    exe = args.bin.resolve()

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(*cmd):
            return subprocess.check_output(cmd, cwd=root)

        def reject(*cmd):
            result = subprocess.run([exe, *cmd], cwd=root, capture_output=True)
            assert result.returncode and result.stderr, cmd

        source = root / "input file.fa"
        source.write_bytes(b">chr1 sample\r\n" + b"acgt" * 22 + b"\r\n>chr2 sample\r\nAACTTNNG")
        bed = root / "ranges.bed"
        bed.write_text("chr2\t1\t6\tx\t0\t-\nchr1\t2\t7\ty\t0\t+\n")
        regions = root / "regions"
        regions.write_text("chr2:2-6\nchr1:3-7\nchr2:2-6\n")
        arc = root / "test.gnc"
        backends = [{"bin_path": exe}]
        if args.lib:
            backends.append({"lib_path": args.lib.resolve()})
        for i, backend in enumerate(backends):
            packed = pygnc.pack(source, arc, **backend)
            packed.unpack(root / str(i))
            assert (root / str(i) / source.name).read_bytes() == source.read_bytes()
            handle = pygnc.open(arc, **backend, zero_decode=True)
            assert handle.backend_mode == ("cli" if i == 0 else "libgnc")
            assert handle.sizes() == {"chr1": 88, "chr2": 8}
            assert handle.gaps() == "chr2\t5\t7\n"
            assert "chr2\t8\t2\t1\t1\t2\t2\t0\t" in handle.composition()
            assert handle.bed(bed) == ">chr2:1-6(-)\nNAAGT\n>chr1:2-7(+)\nGTACG\n"
            assert handle.faidx("chr2:2-6") == ">chr2:2-6\nACTTN\n"
            assert handle.faidx(["chr2:2-6", "chr1:1-3"]).endswith(">chr1:1-3\nACG\n")
            try:
                handle.slice(0, start=1)
            except ValueError:
                pass
            else:
                raise AssertionError("partial slice returned the entire record")
            assert handle.sketch()["zero_sequence_decode"]
            try:
                handle.verify()
            except pygnc.GncError:
                pass
            else:
                raise AssertionError("strict handle allowed reconstruction")
            handle.export_fasta(root / "out.fa")
            assert packed.verify()
        strict = "--zero-decode"
        fasta = (root / "out.fa").read_bytes()
        assert fasta == b">chr1\n" + b"ACGT" * 15 + b"\n" + b"ACGT" * 7 + b"\n>chr2\nAACTTNNG\n"
        assert run(exe, "faidx", arc, strict, "-r", regions) == b">chr2:2-6\nACTTN\n>chr1:3-7\nGTACG\n>chr2:2-6\nACTTN\n"
        reject("twobit", arc, arc)
        reject("faidx", arc, "chr1", "--out", arc)
        index = root / "cache.2bit"
        run(exe, "twobit", strict, arc, index)
        assert run(exe, "bed", "--twobit", index, bed, "--by-name") == run(exe, "bed", arc, bed, "--by-name")
        requests = [f"chr2:{x}-{y}" for x in range(1, 9) for y in range(x, 10)]
        assert run(exe, "faidx", "--twobit", index, *requests) == run(exe, "faidx", arc, *requests)
        index.write_bytes(index.read_bytes()[:-1])
        reject("faidx", "--twobit", index, "chr2")
        if args.lib:
            with pygnc.Reader(arc, lib_path=args.lib) as reader:
                try:
                    copy.copy(reader)
                except TypeError:
                    pass
                else:
                    raise AssertionError("copied native handle")
                assert reader.fetch("chr2", 0, 8) == "AACTTNNG"
                assert reader.fetch("chr1", 1, 5) == "CGTA"
                assert reader.fetch("chr2", 8, 8) == ""
                for q in [("bad", 0, 1), ("chr1", 0, 89), ("chr2", -1, 2), ("chr1", 5, 3)]:
                    try:
                        reader.fetch(*q)
                    except (ValueError, pygnc.GncError):
                        continue
                    raise AssertionError(q)
            try:
                reader.fetch("chr1", 0, 1)
            except pygnc.GncError:
                pass
            else:
                raise AssertionError("closed handle still usable")
        reject("faidx", arc, strict, "chr2:9-10")
        assert run(exe, "faidx", arc, strict, "chr2:8-12") == b">chr2:8-8\nG\n"
        # Exercise arbitrary byte offsets, partial packed bytes and consecutive N runs.
        rng = random.Random(9846)
        seqs = {f"c{i}": "".join(rng.choices("ACGTNN", k=i * 5 + 1)) for i in range(80)}
        motif = "".join(rng.choices("ACGT", k=800))
        seqs["source"] = motif + "N" * 1400 + motif[::-1]
        seqs["inv"] = seqs["source"].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        seqs["edited"] = seqs["source"][:201] + "A" + seqs["source"][202:] + "NN"
        # Force multiple span blocks, including backward source deltas and edits.
        seqs["blocks"] = "".join(motif[i:i + 80] for i in rng.choices(range(720), k=256))
        seqs["blocks_rc"] = seqs["blocks"].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        (root / "random.fa").write_bytes("".join(f">{name} desc\r\n{seq.lower()}\n" for name, seq in seqs.items()).encode())
        run(exe, "pack", "random.fa", "random.gnc")
        run(exe, "pack", "--index", "random.fa", "indexed.gnc")
        assert json.loads(run(exe, "verify", "indexed.gnc"))["num_extensions"] == 1
        run(exe, "unpack", "indexed.gnc", "recovered")
        assert (root / "recovered/random.fa").read_bytes() == (root / "random.fa").read_bytes()
        for k in ("1", "21", "31", "32", "63"):
            def sketches(archive):
                return json.loads(run(exe, "sketch", strict, archive, "-k", k, "-s", "127"))["sketches"]
            assert sketches("random.gnc") == sketches("indexed.gnc")
        run(exe, "twobit", strict, "random.gnc", "random.2bit")
        queries, expected = [], []
        names = list(seqs)
        for _ in range(10000):
            name = rng.choice(names)
            seq = seqs[name]
            lo = rng.randrange(len(seq))
            hi = rng.randint(lo + 1, len(seq))
            queries.append((name, lo, hi))
            expected.append(f">{name}:{lo+1}-{hi}\n")
            expected.extend(seq[j:min(hi, j + 60)] + "\n" for j in range(lo, hi, 60))
        (root / "queries").write_text("".join(f"{r}:{l+1}-{h}\n" for r, l, h in queries))
        for options in [("random.gnc", strict), ("indexed.gnc", strict), ("random.2bit", "--twobit")]:
            assert run(exe, "faidx", *options, "-r", "queries") == "".join(expected).encode()
        assert run(exe, "slice", "indexed.gnc", "source", "799", "850", strict) == run(
            exe, "slice", "random.gnc", "source", "799", "850", strict)
        (root / "random.bed").write_text("source\t799\t850\t.\t0\t-\ninv\t0\t17\t.\t0\t+\n")
        assert run(exe, "bed", "indexed.gnc", "random.bed", strict, "--by-name") == run(
            exe, "bed", "random.gnc", "random.bed", strict, "--by-name")
        if args.lib:
            with pygnc.Reader(root / "indexed.gnc", lib_path=args.lib) as reader:
                for name, lo, hi in queries:
                    assert reader.fetch(name, lo, hi) == seqs[name][lo:hi]
        for cmd in (("sketch", arc, "-s", "4x"), ("sizes", arc, "--out"),
                    ("faidx", arc, "--all", "chr1"), ("bed", arc, bed, "--all", "--by-name"),
                    ("qc", arc, "--zero-decdoe"), ("sketch", arc, "-k", "-1"),
                    ("qc", arc, "--out", strict), ("qc", arc, "extra")):
            reject(*cmd)
        if args.external:
            run("samtools", "faidx", "out.fa")
            assert run(exe, "faidx", arc, strict) == (root / "out.fa.fai").read_bytes()
            assert run("samtools", "faidx", "out.fa", "-r", regions) == run(exe, "faidx", arc, strict, "-r", regions)
            assert run("bedtools", "getfasta", "-s", "-fi", "out.fa", "-bed", bed) == run(exe, "bed", arc, bed, strict, "--by-name")
            assert run("seqkit", "fx2tab", "-n", "-i", "-l", "out.fa") == run(exe, "sizes", arc, strict)
        # Byte exceptions outside the twoBit alphabet stay in the original core.
        (root / "iupac.fa").write_bytes(b">one desc\r\nacgtryswNN\n>two\nY")
        run(exe, "pack", "--index", "iupac.fa", "iupac.gnc")
        assert run(exe, "faidx", "iupac.gnc", strict, "one:3-9", "two") == b">one:3-9\nGTRYSWN\n>two\nY\n"
        # A terminal repeat can share one fragment with the last literal.
        # The fast hash walk must resolve the virtual suffix on both codecs.
        from test_carrier_sketch import oracle
        for seq in ("ACGTCG" + "T" * 150, "N" * 151, "AGT" * 9 + "A" * 130):
            source.write_text(">tail\n" + seq + "\n")
            for encoder in (["pack"], ["c", "--no-panel"]):
                run(exe, *encoder, source, arc)
                for k in (3, 21, 33):
                    doc = json.loads(run(exe, "sketch", arc, "-k", str(k), "-s", "100"))
                    assert doc["sketches"][0]["hashes"] == oracle(seq, k, 100)

        # Enforce both the panel exporter and strict named intervals on aligned rows.
        panel = root / "panel.fa"
        panel.write_bytes(b"".join(f">S{i}\n".encode() + b"ACGT" * 100 + (b"A\n" if i else b"T\n") for i in range(10)))
        run(exe, "c", "--aligned", panel, arc)
        assert run(exe, "faidx", strict, arc, "--all").replace(b"\n", b"") == panel.read_bytes().replace(b"\n", b"")
        if args.lib:
            with pygnc.Reader(arc, lib_path=args.lib) as reader:
                assert reader.fetch("S1", 397, 401) == "CGTA"
        reject("faidx", arc, strict, "S1:402-403")
        vcf = root / "panel.vcf.gz"
        for backend in backends:
            handle = pygnc.open(arc, zero_decode=True, **backend)
            text = handle.vcf()
            assert handle.vcf(out="-") == text
            assert gzip.decompress(handle.vcf(bgzf=True)).decode() == text
            assert handle.vcf(bgzf=True, out=vcf)["bgzf"]
            assert gzip.decompress(vcf.read_bytes()).decode() == text
        if args.external:
            run("bgzip", "-t", vcf)
            run("tabix", "-p", "vcf", vcf)
            expected = "".join(line for line in text.splitlines(True) if not line.startswith("#"))
            assert expected.startswith("REF0\t401\t")
            assert run("tabix", vcf, "REF0:401-401") == expected.encode()
        bed.write_text("S1\t397\t401\n")
        assert run(exe, "bed", arc, bed, strict, "--by-name") == b">S1:397-401(+)\nCGTA\n"


if __name__ == "__main__":
    main()
