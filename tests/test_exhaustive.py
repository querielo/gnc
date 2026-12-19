#!/usr/bin/env python3
"""Exhaustive verification, boundary-condition, phylogenetic, negative/corruption,
and randomized property-based fuzz suite for GNC v1.0.0.

Covers:
  1. Degenerate & boundary sequence lengths (1 bp .. 1025 bp, exact K / MIN_MATCH / BMA thresholds)
  2. Homopolymers, multi-period tandem repeats, all-IUPAC, unrelated records, extreme length skew
  3. Dense Fwd/RC SNPs, Fwd/RC indels (d=1..48), multi-clade handoff, multi-thread (-t 1, 4, 8)
  4. Full-FASTA torture cases (CRLF/LF, no EOF newline, blank lines, mixed wraps, soft-masking edge cases)
  5. Mode 2 64-bit word boundaries (M = 2, 3, 4, 63, 64, 65, 128, 130), multiallelic + N columns,
     palindromic --rc search, window edge cases, NJ phylogenetic clade recovery, PCR +/- orientations,
     BED comments/clamping, consensus thresholds, regions zero-SNP audit, subset reordering/duplicates
  6. Negative / malformed / truncated archive robustness (must fail cleanly, never crash/SIGSEGV)
  7. Randomized property-based fuzzing across 30 diverse synthetic genomes (safe under ASan + UBSan)
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import random
import struct
import subprocess
import tempfile
import zlib
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def run_ok(cmd: list[str]) -> str:
    # Historical fixtures assert the deprecated event projection. New default is tested separately.
    if len(cmd)>1 and cmd[1] in {"dist","ani","tree","cluster","window","sfs","regions","fst","ld","markers","gwas","paf","gfa"}:
        cmd = [*cmd, "--legacy-projection"]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise AssertionError(f"Expected exit 0, got {r.returncode}: {' '.join(cmd)}\nSTDERR:\n{r.stderr}\nSTDOUT:\n{r.stdout}")
    return r.stdout


def run_must_fail_cleanly(cmd: list[str]) -> None:
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", timeout=30)
    # Must fail with normal positive exit code (1), NEVER signal crash (<0 or >=128) or sanitizer error
    assert r.returncode > 0 and r.returncode < 128, (
        f"Expected clean error exit (1..127), got {r.returncode}: {' '.join(cmd)}\nSTDERR:\n{r.stderr}"
    )
    assert "AddressSanitizer" not in r.stderr and "LeakSanitizer" not in r.stderr and "runtime error:" not in r.stderr, (
        f"Sanitizer error on {' '.join(cmd)}:\n{r.stderr}"
    )


def run_no_crash(cmd: list[str]) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", timeout=30)
    assert r.returncode >= 0 and r.returncode < 128, (
        f"Signal crash rc={r.returncode} on {' '.join(cmd)}\nSTDERR:\n{r.stderr}"
    )
    assert "AddressSanitizer" not in r.stderr and "LeakSanitizer" not in r.stderr and "runtime error:" not in r.stderr, (
        f"Sanitizer error on {' '.join(cmd)}:\n{r.stderr}"
    )
    return r


def write_canon_fasta(path: Path, seqs: list[str]) -> None:
    with path.open("w", newline="\n") as f:
        for i, s in enumerate(seqs):
            f.write(f">seq{i}\n{s}\n")


def read_fasta_seqs(path: Path) -> list[str]:
    seqs, cur = [], []
    has_rec = False
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if has_rec:
                seqs.append("".join(cur))
                cur = []
            has_rec = True
        else:
            s = line.strip()
            if s:
                cur.append(s)
    if has_rec:
        seqs.append("".join(cur))
    return seqs


def assert_lossless(gnc: str, tmp: Path, seqs: list[str], tag: str, flags_list=None) -> Path:
    fa = tmp / f"{tag}.fa"
    write_canon_fasta(fa, seqs)
    orig_h = sha256_bytes(fa.read_bytes())
    last_arc = tmp / f"{tag}.gnc"
    if flags_list is None:
        flags_list = [[], ["--max"]]
    for fi, flags in enumerate(flags_list):
        arc = tmp / f"{tag}_{fi}.gnc"
        dec = tmp / f"{tag}_{fi}.dec.fa"
        run_ok([gnc, "c", *flags, str(fa), str(arc)])
        run_ok([gnc, "d", str(arc), str(dec)])
        assert sha256_bytes(dec.read_bytes()) == orig_h, f"Lossless mismatch on {tag} flags={flags}"
        last_arc = arc
    return last_arc


# -----------------------------------------------------------------------------
# 1. Degenerate, Boundary, Homopolymer, Tandem, IUPAC, Multi-Thread Codec Tests
# -----------------------------------------------------------------------------
def test_codec_boundaries_and_edge_cases(gnc: str, tmp: Path) -> None:
    rng = random.Random(2026)

    # Exact length boundaries crossing K=16, MIN_MATCH=20, MIN_INDEX_LIT=24, BMA/Order-6 switch=1024
    for L in (1, 2, 3, 15, 16, 17, 19, 20, 23, 24, 25, 63, 64, 65, 512, 1023, 1024, 1025, 2048):
        s = "".join(rng.choice("ACGT") for _ in range(L))
        assert_lossless(gnc, tmp, [s], f"single_len_{L}")

    # Single non-ACGT / IUPAC single-base records
    for ch in ("N", "R", "Y", "K", "M", "S", "W", "B", "D", "H", "V"):
        assert_lossless(gnc, tmp, [ch], f"single_iupac_{ch}")

    # Pure homopolymers (triggers OP_TANDEM period=1 + all-exception N stream)
    for ch in ("A", "C", "G", "T", "N"):
        assert_lossless(gnc, tmp, [ch * 4000, ch * 4000], f"homopoly_{ch}")

    # Multi-period tandem repeats (microsatellites & minisatellites)
    for per in (2, 3, 4, 6, 7, 13, 21, 50):
        unit = "".join(rng.choice("ACGT") for _ in range(per))
        s0 = unit * 80
        s1 = "ACGT" * 5 + unit * 90 + "TGCA" * 5
        assert_lossless(gnc, tmp, [s0, s1], f"tandem_p{per}")

    # 100% IUPAC heavy collection + mixed ACGT/IUPAC
    iupac_alpha = "ACGTNRYSWKMBDHV"
    s_iupac0 = "".join(rng.choice(iupac_alpha) for _ in range(3000))
    s_iupac1 = s_iupac0[:1000] + "MRYSWK" + s_iupac0[1006:2000] + revcomp(s_iupac0[200:500]) + s_iupac0[2300:]
    assert_lossless(gnc, tmp, [s_iupac0, s_iupac1], "heavy_iupac")

    # Extreme length skew (tiny rec0 + huge rec1, and huge rec0 + tiny rec1)
    big = "".join(rng.choice("ACGT") for _ in range(25000))
    assert_lossless(gnc, tmp, ["ACGTACGT", big, "A"], "skew_small_rec0")
    assert_lossless(gnc, tmp, [big, "T", big[:500] + "G" + big[501:]], "skew_big_rec0")

    # Identical records (0 variants) & completely unrelated records (0 matches)
    assert_lossless(gnc, tmp, [big[:4000]] * 10, "identical_10")
    unrel = ["".join(rng.choice("ACGT") for _ in range(3000)) for _ in range(6)]
    assert_lossless(gnc, tmp, unrel, "unrelated_6")

    # Single-record dispersed forward + RC repeats + palindromes
    block = "".join(rng.choice("ACGT") for _ in range(600))
    pal = block[:150] + revcomp(block[:150])
    rep_seq = block + "".join(rng.choice("ACGT") for _ in range(400)) + block + revcomp(block) + pal + ("A" * 100) + block
    assert_lossless(gnc, tmp, [rep_seq], "single_self_repeats")

    # Dense Fwd & RC SNPs + Fwd & RC small indels (d=1, 3, 15, 48) + multi-clade handoff
    ref = "".join(rng.choice("ACGT") for _ in range(18000))
    cladeA = list(ref)
    for p in range(100, 17000, 35):
        cladeA[p] = "G" if cladeA[p] == "A" else ("A" if cladeA[p] == "G" else ("T" if cladeA[p] == "C" else "C"))
    cladeA_s = "".join(cladeA)
    # Create sister clade with Fwd + RC indels d in {1, 3, 15, 48}
    s_indel = (
        cladeA_s[:2000]
        + "A"  # ins 1
        + cladeA_s[2000:4000]
        + cladeA_s[4003:6000]  # del 3
        + "".join(rng.choice("ACGT") for _ in range(15))  # ins 15
        + cladeA_s[6000:8000]
        + cladeA_s[8048:10000]  # del 48
        + revcomp(cladeA_s[10500:12500])[:900]
        + "TTT"  # RC ins 3
        + revcomp(cladeA_s[10500:12500])[900:1400]
        + revcomp(cladeA_s[10500:12500])[1412:]  # RC del 12
        + cladeA_s[13000:]
    )
    # Multi-thread (-t 1, -t 4, -t 8) and --no-panel
    assert_lossless(
        gnc, tmp, [ref, cladeA_s, s_indel, cladeA_s[:9000] + ref[9000:], revcomp(s_indel)],
        "clade_rc_indels_mt",
        flags_list=[["-t", "1"], ["--max", "-t", "1"], ["-t", "4"], ["--max", "-t", "8"], ["--no-panel", "--max"]],
    )
    print("  [PASS] 1. Codec boundaries, homopolymers, tandems, IUPAC, indels, RC, clade handoff, MT (-t 1/4/8)")


# -----------------------------------------------------------------------------
# 2. Full-FASTA (Mode 3 cf/df) Torture Cases
# -----------------------------------------------------------------------------
def test_native_penalty(gnc: str, tmp: Path) -> None:
    """Check full archive selection on both sides of the retired cutoffs."""
    rng = random.Random(460)
    root = rng.choices("ACGT", k=4096)
    rows = []
    for _ in range(12):
        row = root.copy()
        for j in rng.sample(range(len(root)), 480):
            row[j] = rng.choice("ACGT")
        rows.append("".join(row))
    src = tmp / "penalty.fa"
    paths = tmp / "penalty.txt"
    paths.write_text(str(src) + "\n")
    dst = tmp / "penalty.gnc"
    cmd = [gnc, "cf", "-I", str(paths)]
    cases = [(rows, ["--no-panel"]), (["N" * 4096 + r for r in rows], []),
             (["Nn" * 2304 + r for r in rows], ["--index"]),
             (rows * 22, ["--no-panel"]), ([rows[0]], []), ([rows[0]] * 4, [])]
    for i, (records, flags) in enumerate(cases):
        src.write_bytes(b"".join(f">S{j}\r\n{r}\r\n".encode() for j, r in enumerate(records)))
        def encode(*extra):
            run_ok([*cmd, "--max", *flags, *extra, str(dst)])
            return dst.read_bytes()
        six, three = encode("--penalty", "6"), encode("--penalty", "3")
        auto = encode()
        assert len(auto) == min(len(six), len(three)) and auto in (six, three)
        if i == 0:
            assert len(three) < len(six)
        out = tmp / f"penalty-{i}"
        run_ok([gnc, "df", str(dst), str(out)])
        assert (out / src.name).read_bytes() == src.read_bytes()
        assert json.loads(run_ok([gnc, "verify", str(dst)]))["native_metadata_verified"]
    for args in (["--penalty", "3"], ["--max", "--penalty", "4"], ["--max", "--penalty", "3x"]):
        run_must_fail_cleanly([*cmd, *args, str(dst)])


def test_native_panel(gnc: str, tmp: Path) -> None:
    rng = random.Random(420)
    root = "N" + "".join(rng.choices("ACGT", k=4095))
    rows = []
    for i in range(32):
        row = list(root)
        for j in rng.sample(range(len(root)), 12):
            row[j] = rng.choice("ACGTN")
        rows.append("".join(row))
    files = [tmp / "first.fa", tmp / "second.fa"]
    for part, file in enumerate(files):
        data = "\r\n".join(f">row {i} | test\r\n{s[:77]}\r\n\r\n{s[77:]}"
                           for i, s in enumerate(rows) if i // 16 == part)
        file.write_bytes(data.encode())
    paths = tmp / "panel.txt"
    paths.write_text("".join(f"{p}\n" for p in files))
    arc = tmp / "native.gnc"

    def check(tag, *options):
        run_ok([gnc, "cf", "--max", *options, "-I", str(paths), str(arc)])
        info = json.loads(run_ok([gnc, "verify", str(arc)]))
        out = tmp / tag
        run_ok([gnc, "df", str(arc), str(out)])
        for file in files:
            assert file.read_bytes() == (out / file.name).read_bytes()
        return info

    old = check("struct", "--no-panel")
    assert old["archive_mode"] == "full_fasta_synteny_dag"
    assert check("indexed", "--index")["archive_mode"] == old["archive_mode"]
    info = check("panel")
    assert info["archive_mode"] == "full_fasta_carrier_panel"
    assert info["archive_bytes"] < old["archive_bytes"]
    assert info["alignment_status"] == "positional_unverified"
    for field in ("native_content_sha256", "content_sha256"):
        assert info[field] and info[field] == old[field]
    assert "second.fa\trow 31 | test" in run_ok([gnc, "list", str(arc)])
    run_must_fail_cleanly([gnc, "dist", str(arc)])
    run_ok([gnc, "dist", str(arc), "--allow-unverified-alignment"])
    canon = tmp / "canonical.fa"
    write_canon_fasta(canon, rows)
    other = tmp / "aligned.gnc"
    run_ok([gnc, "c", "--aligned", str(canon), str(other)])

    def hashes(path):
        result = json.loads(run_ok([gnc, "sketch", str(path)]))
        assert result["zero_sequence_decode"]
        return [s["hashes"] for s in result["sketches"]]

    assert hashes(arc) == hashes(other)

    # Reseal the CRC so that the reader must check feature and trust bits.
    good = arc.read_bytes()
    assert good[7:9] == b"\x01\x01"
    core = good.index(b"GNC\0\x82")
    # Row count is one byte and width 4096 is two. Mismatched widths
    # exercise both the structural output bound and the final length check.
    for offset, value in ((7, 0), (8, 3), (core + 4, 1), (core + 7, 31), (core + 7, 33)):
        body = bytearray(good[:-4])
        body[offset] = value
        arc.write_bytes(body + struct.pack("<I", zlib.crc32(body)))
        run_must_fail_cleanly([gnc, "verify", str(arc)])
        run_must_fail_cleanly([gnc, "df", str(arc), str(tmp / "invalid")])
        assert not (tmp / "invalid").exists()
    # A late exception must also preserve every earlier all-uppercase record.
    data = files[-1].read_bytes()
    for tag, last in (("masked", b"a"), ("iupac", b"R"), ("nonascii", b"\xff")):
        files[-1].write_bytes(data[:-1] + last)
        assert check(tag)["archive_mode"] == old["archive_mode"]


def test_full_fasta_torture(gnc: str, tmp: Path) -> None:
    rng = random.Random(777)
    base = "".join(rng.choice("ACGT") for _ in range(6000))

    # Case A: All uppercase (any_lc == False path)
    d_up = tmp / "ff_up"
    d_up.mkdir()
    f_up1 = d_up / "u1.fa"
    f_up2 = d_up / "u2.fa"
    f_up1.write_bytes((">contig1 | pipe | space\n" + base + "\n").encode("ascii"))
    f_up2.write_bytes((">contig2\n" + base[:3000] + "A" + base[3001:] + "\n").encode("ascii"))
    fl = tmp / "up.txt"
    fl.write_text(f"{f_up1}\n{f_up2}\n")
    arc_up = tmp / "up.gnc"
    out_up = tmp / "up_out"
    run_ok([gnc, "cf", "--max", "-I", str(fl), str(arc_up)])
    run_ok([gnc, "df", str(arc_up), str(out_up)])
    for fp in (f_up1, f_up2):
        assert sha256_bytes(fp.read_bytes()) == sha256_bytes((out_up / fp.name).read_bytes())

    # Case B: Soft-masking torture (100% lc, alternating, RC lc, tandem lc, CRLF, no EOF newline,
    # blank lines, empty header '>', ragged wraps, lowercase IUPAC r/y/k/m/n, multi-contig)
    d_lc = tmp / "ff_lc"
    d_lc.mkdir()
    files = []
    # File 0: 100% lowercase + CRLF + trailing blank lines
    s0 = base.lower()
    raw0 = ">\r\n" + "\r\n".join(s0[i : i + 60] for i in range(0, len(s0), 60)) + "\r\n\r\n\r\n"
    f0 = d_lc / "all_lower_crlf.fna"
    f0.write_bytes(raw0.encode("ascii"))
    files.append(f0)

    # File 1: Alternating case + lowercase IUPAC + no trailing newline at EOF + 3 contigs
    s1a = "".join(c.lower() if i % 2 == 0 else c for i, c in enumerate(base[:2000]))
    s1b = "rYkMnN" + ("a" * 80) + revcomp(base[500:1500]).lower()
    s1c = "g"  # single-base lowercase contig with NO trailing newline!
    raw1 = f">c1a\n{s1a[:73]}\n{s1a[73:211]}\n{s1a[211:]}\n>c1b desc=rc_tandem\n{s1b}\n>c1c\n{s1c}"
    f1 = d_lc / "ragged_no_eof_nl.fa"
    f1.write_bytes(raw1.encode("ascii"))
    files.append(f1)

    # File 2: Shared reference-copied lowercase + flipped-case region + long 400-char header
    s2 = list(base)
    for i in range(0, 3000):
        s2[i] = s2[i].lower()
    s2[0] = "a"
    s2[-1] = "t"
    long_hdr = ">" + "H" * 400 + "\n"
    s2_s = "".join(s2)
    raw2 = long_hdr + "\n".join(s2_s[i : i + 80] for i in range(0, len(s2_s), 80)) + "\n"
    f2 = d_lc / "long_hdr_softmask.fasta"
    f2.write_bytes(raw2.encode("ascii"))
    files.append(f2)

    fl2 = tmp / "lc.txt"
    fl2.write_text("\n".join(str(p) for p in files) + "\n")
    for flags in ([], ["--max"], ["--max", "-t", "4"]):
        arc_lc = tmp / f"lc_{len(flags)}.gnc"
        out_lc = tmp / f"lc_out_{len(flags)}"
        run_ok([gnc, "cf", *flags, "-I", str(fl2), str(arc_lc)])
        run_ok([gnc, "df", str(arc_lc), str(out_lc)])
        for fp in files:
            assert sha256_bytes(fp.read_bytes()) == sha256_bytes((out_lc / fp.name).read_bytes()), (
                f"Full-FASTA byte mismatch on {fp.name} flags={flags}"
            )
    # Verify gnc list on Mode 3 reports all 5 contigs across 3 files accurately
    ls_out = run_ok([gnc, "list", str(tmp / "lc_1.gnc")]).splitlines()
    assert len(ls_out) == 6  # header + 1 + 3 + 1 contigs
    assert "all_lower_crlf.fna" in ls_out[1]
    assert "ragged_no_eof_nl.fa" in ls_out[2]
    assert "long_hdr_softmask.fasta" in ls_out[5]
    print("  [PASS] 2. Full-FASTA torture (all-upper, all-lower, CRLF, no EOF nl, blank lines, empty/400B hdrs, RC lc)")


# -----------------------------------------------------------------------------
# 3. Mode 2 64-Bit Word Boundaries (M = 2, 3, 4, 63, 64, 65, 128, 130) & Edge Cases
# -----------------------------------------------------------------------------
def make_aligned_edge_panel(rng: random.Random, m: int, n: int) -> list[str]:
    root = [rng.choice("ACGT") for _ in range(n)]
    seqs = [list(root) for _ in range(m)]
    # Plant variants at bit-63/64 position boundary (60..68), start (0..2), end (n-3..n-1), and quadallelic + N
    special_pos = [0, 1, 62, 63, 64, 65, n // 2, n - 2, n - 1]
    for p in special_pos:
        if p >= n:
            continue
        alts = [b for b in "ACGT" if b != root[p]]
        for s in range(1, m):
            if s % 5 == 1:
                seqs[s][p] = alts[0]
            elif s % 5 == 2:
                seqs[s][p] = alts[1]
            elif s % 5 == 3:
                seqs[s][p] = alts[2]
            elif s % 5 == 4 and p == 64:
                seqs[s][p] = "N"
    # Ensure a palindrome exists at pos 120..128 in all samples (for --rc non-double-count test!)
    if n >= 200:
        pal = "ACGTACGT"
        for s in range(m):
            for j, ch in enumerate(pal):
                seqs[s][120 + j] = ch
    return ["".join(s) for s in seqs]


def test_mode2_word_boundaries_and_edge_ops(gnc: str, tmp: Path) -> None:
    rng = random.Random(31415)

    # 3A. Zero-variant identical aligned panel (S=0 -> pi=0, theta_w=0, tajima_D=null (0/0), whole seq conserved!)
    ident = ["".join(rng.choice("ACGT") for _ in range(1500))] * 8
    arc0 = assert_lossless(gnc, tmp, ident, "mode2_zero_var", flags_list=[["--aligned"]])
    st0 = json.loads(run_ok([gnc, "stats", str(arc0)]))
    assert st0["segregating_sites"] == 0 and st0["nucleotide_diversity_pi"] == 0.0 and st0["tajimas_D"] is None
    sfs0 = json.loads(run_ok([gnc, "sfs", str(arc0)]))
    assert sfs0["segregating_sites"] == 0
    cons0_bed = tmp / "cons0.bed"
    rj0 = json.loads(run_ok([gnc, "regions", str(arc0), "--type", "conserved", "--min-len", "1000", "--out", str(cons0_bed)]))
    assert rj0["num_regions"] == 1
    assert cons0_bed.read_text().startswith("REF0\t0\t1500\t")
    # NJ tree on all-0 distances must produce valid Newick with no NaN/negative branch lengths
    nwk0 = run_ok([gnc, "tree", str(arc0)]).strip()
    assert nwk0.endswith(";") and "nan" not in nwk0.lower() and "-" not in nwk0

    # 3B. Exact 64-bit sample-word boundaries: M = 2, 3, 4, 63, 64, 65, 128, 130
    for m in (2, 3, 4, 63, 64, 65, 128, 130):
        seqs = make_aligned_edge_panel(rng, m=m, n=320)
        arc = assert_lossless(gnc, tmp, seqs, f"mode2_M{m}", flags_list=[["--max", "--aligned"]])

        # Verify stats & sfs (undefined Tajima's D -> null for M < 4!)
        st = json.loads(run_ok([gnc, "stats", str(arc)]))
        assert st["archive_mode"] == "aligned_carrier_panel"
        if m < 4:
            assert st["tajimas_D"] is None
        else:
            assert st["tajimas_D"] is not None and not math.isnan(st["tajimas_D"]) and not math.isinf(st["tajimas_D"])

        # Verify 100% bit-exact M x M dist (including quadallelic + N at pos 64 under exact policy!)
        dt = tmp / f"dist_M{m}.tsv"
        run_ok([gnc, "dist", "--missing-policy", "exact", str(arc), "--out", str(dt)])
        lines = dt.read_text().splitlines()
        assert len(lines) == m + 1
        # Check every pair for small M, and boundary rows (0, 1, 62, 63, 64, m-1) for large M
        check_rows = range(m) if m <= 10 else sorted(r for r in {0, 1, 62, 63, 64, m - 2, m - 1} if 0 <= r < m)
        for i in check_rows:
            got_row = [int(x) for x in lines[i + 1].split("\t")[1:]]
            exp_row = [sum(1 for a, b in zip(seqs[i], seqs[j]) if a != b) for j in range(m)]
            assert got_row == exp_row, f"Bit-exact dist mismatch at M={m}, row={i}"

        # Verify 100% exact VCF reconstruction
        vf = tmp / f"vcf_M{m}.vcf"
        run_ok([gnc, "vcf", str(arc), "--out", str(vf)])
        rebuilt = [list(seqs[0]) for _ in range(m)]
        for line in vf.read_text().splitlines():
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            p0 = int(parts[1]) - 1
            alleles = [parts[3]] + parts[4].split(",")
            for si, g in enumerate(int(x) for x in parts[9:]):
                rebuilt[si][p0] = alleles[g]
        assert ["".join(r) for r in rebuilt] == seqs, f"VCF exact round-trip failed for M={m}"

        # Verify search across pos 60..75 (crossing 64-bit position word!) and palindromic --rc non-double-count
        pat_cross = seqs[m - 1][56:72]
        for d in (0, 1, 2):
            sj = json.loads(run_ok([gnc, "search", str(arc), pat_cross, "-d", str(d), "--max-hits", "10000"]))
            got = {h["pos"]: h["samples"] for h in sj["hits"]}
            exp = {}
            L = len(pat_cross)
            for pos in range(len(seqs[0]) - L + 1):
                hits = [si for si in range(m) if sum(1 for a, b in zip(seqs[si][pos : pos + L], pat_cross) if a != b) <= d]
                if hits:
                    exp[pos] = hits
            assert got == exp, f"search d={d} mismatch at M={m}"

        # Palindrome "ACGTACGT" with --rc must have rc_occ == 0 (never double-count self-RC!)
        pal_j = json.loads(run_ok([gnc, "search", str(arc), "ACGTACGT", "-d", "0", "--rc"]))
        assert pal_j["results"][0]["rc_occ"] == 0 and pal_j["results"][0]["fwd_occ"] >= m

        # Slice boundary clamping: start==end, end>len, start>end, last sample
        assert run_ok([gnc, "slice", str(arc), str(m - 1), "50", "50"]).splitlines()[1] == ""
        assert run_ok([gnc, "slice", str(arc), str(m - 1), "300", "9999"]).splitlines()[1] == seqs[m - 1][300:]
        assert run_ok([gnc, "slice", str(arc), str(m - 1), "100", "50"]).splitlines()[1] == ""

        # Tree validity for M=2, 3, ..., 130
        nwk = run_ok([gnc, "tree", str(arc)]).strip()
        assert nwk.endswith(";") and nwk.count("(") == nwk.count(")")
        assert f"S0:" in nwk and f"S{m - 1}:" in nwk

    # 3C. Ground-truth phylogenetic topology recovery (3 strongly separated clades -> NJ must cluster clades!)
    root = list("".join(rng.choice("ACGT") for _ in range(3000)))
    # Clade A: S0, S1; Clade B: S2, S3; Clade C: S4, S5
    phylo = [list(root) for _ in range(6)]
    for p in range(0, 60):
        alt = "G" if root[p] != "G" else "A"
        phylo[0][p] = phylo[1][p] = alt
    for p in range(100, 160):
        alt = "T" if root[p] != "T" else "C"
        phylo[2][p] = phylo[3][p] = alt
    for p in range(200, 260):
        alt = "C" if root[p] != "C" else "G"
        phylo[4][p] = phylo[5][p] = alt
    # Small tip divergence
    for s in range(6):
        phylo[s][400 + s * 5] = "A" if root[400 + s * 5] != "A" else "T"
    arc_ph = assert_lossless(gnc, tmp, ["".join(x) for x in phylo], "phylo_3clade", flags_list=[["--max"]])
    nwk_ph = run_ok([gnc, "tree", str(arc_ph)]).strip()
    # Parse Newick and verify exact additive patristic distances match true Hamming distance matrix (topology + branch lengths!)
    def parse_newick_patristic(s: str) -> dict[tuple[str, str], float]:
        s = s.strip().rstrip(";")
        adj: dict[int, list[tuple[int, float]]] = {}
        leaves: dict[str, int] = {}
        nid = [0]
        pos = [0]

        def parse_node() -> tuple[int, float]:
            u = nid[0]
            nid[0] += 1
            adj[u] = []
            if pos[0] < len(s) and s[pos[0]] == "(":
                pos[0] += 1
                while True:
                    v, w = parse_node()
                    adj[u].append((v, w))
                    adj[v].append((u, w))
                    if pos[0] < len(s) and s[pos[0]] == ",":
                        pos[0] += 1
                    else:
                        break
                assert s[pos[0]] == ")"
                pos[0] += 1
            name_start = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ":,)":
                pos[0] += 1
            name = s[name_start : pos[0]]
            if name:
                leaves[name] = u
            w = 0.0
            if pos[0] < len(s) and s[pos[0]] == ":":
                pos[0] += 1
                w_start = pos[0]
                while pos[0] < len(s) and s[pos[0]] not in ",)":
                    pos[0] += 1
                w = float(s[w_start : pos[0]])
            return u, w

        parse_node()
        pat: dict[tuple[str, str], float] = {}
        for lname, start in leaves.items():
            dist = {start: 0.0}
            stack = [start]
            while stack:
                u = stack.pop()
                for v, w in adj[u]:
                    if v not in dist:
                        dist[v] = dist[u] + w
                        stack.append(v)
            for oname, target in leaves.items():
                pat[(lname, oname)] = dist[target]
        return pat

    pat = parse_newick_patristic(nwk_ph)
    seqs_ph_tmp = ["".join(x) for x in phylo]
    for i in range(6):
        for j in range(6):
            exp_d = sum(1 for a, b in zip(seqs_ph_tmp[i], seqs_ph_tmp[j]) if a != b)
            got_d = pat[(f"S{i}", f"S{j}")]
            assert abs(got_d - exp_d) < 1e-2, f"NJ patristic mismatch ({i},{j}): got {got_d}, exp {exp_d} in {nwk_ph}"

    # 3D. Overlapping windows, window > L, and consensus threshold edge cases
    win_ov = tmp / "win_ov.tsv"
    run_ok([gnc, "window", str(arc_ph), "--size", "1000", "--step", "500", "--out", str(win_ov)])
    assert len(win_ov.read_text().splitlines()) == 6  # [0,1000), [500,1500), [1000,2000), [1500,2500), [2000,3000)
    win_big = tmp / "win_big.tsv"
    run_ok([gnc, "window", str(arc_ph), "--size", "99999", "--step", "99999", "--out", str(win_big)])
    assert len(win_big.read_text().splitlines()) == 2  # header + 1 clamped window

    # PCR reverse-orientation ('-') and max-len cutoff + BED comments/track/3-col + subset duplicate/reordered
    seqs_ph = ["".join(x) for x in phylo]
    # Reverse orientation: primer_fwd binds on '-' strand downstream of primer_rev on '+' strand
    pr_left = seqs_ph[0][1000:1020]
    pf_right = revcomp(seqs_ph[0][1380:1400])
    pcr_rev = json.loads(run_ok([gnc, "pcr", str(arc_ph), pf_right, pr_left, "-d", "0", "--max-len", "500"]))
    assert pcr_rev["samples_amplified"] == 6 and all(a["strand"] == "-" and a["len"] == 400 for a in pcr_rev["amplicons"])
    # Cutoff test: max-len 399 must find 0 amplicons!
    pcr_cut = json.loads(run_ok([gnc, "pcr", str(arc_ph), pf_right, pr_left, "-d", "0", "--max-len", "399"]))
    assert pcr_cut["total_amplicons"] == 0

    bed_tr = tmp / "track_comments.bed"
    bed_tr.write_text("# comment\ntrack name=t\nbrowser position chr1:1-10\nC\t10\t40\nC\t2980\t9999\tclip\t0\t-\n")
    bed_o = tmp / "bed_o.fa"
    run_ok([gnc, "bed", str(arc_ph), str(bed_tr), "--rec", "3", "--out", str(bed_o)])
    bseqs = read_fasta_seqs(bed_o)
    assert bseqs[0] == seqs_ph[3][10:40] and bseqs[1] == revcomp(seqs_ph[3][2980:])

    # Subset: reversed order + duplicate index
    sub_a = tmp / "sub_dup.gnc"
    sub_d = tmp / "sub_dup.fa"
    run_ok([gnc, "subset", str(arc_ph), "5,2,2,0", str(sub_a)])
    run_ok([gnc, "d", str(sub_a), str(sub_d)])
    assert read_fasta_seqs(sub_d) == [seqs_ph[5], seqs_ph[2], seqs_ph[2], seqs_ph[0]]
    print("  [PASS] 3. Mode 2 64-bit word boundaries (M=2..130), S=0, NJ topology, PCR '-', BED/window/subset edges")


# -----------------------------------------------------------------------------
# 4. Negative, Truncated, & Corrupted Archive Robustness (Zero Crashes!)
# -----------------------------------------------------------------------------
def test_corrupted_and_negative_inputs(gnc: str, tmp: Path) -> None:
    rng = random.Random(999)
    # Build valid Mode 1, Mode 2, and Mode 3 archives
    s_m2 = make_aligned_edge_panel(rng, m=6, n=400)
    arc_m2 = assert_lossless(gnc, tmp, s_m2, "neg_m2", flags_list=[["--max"]])

    s_m1 = ["".join(rng.choice("ACGT") for _ in range(1500)), "".join(rng.choice("ACGT") for _ in range(1600))]
    arc_m1 = assert_lossless(gnc, tmp, s_m1, "neg_m1", flags_list=[["--max"]])

    # 4A. Empty file, bad magic, bad mode byte
    empty_f = tmp / "empty.gnc"
    empty_f.write_bytes(b"")
    bad_magic = tmp / "bad_magic.gnc"
    bad_magic.write_bytes(b"NOPE\x01\x00\x00\x00")
    bad_mode = tmp / "bad_mode.gnc"
    bad_mode.write_bytes(b"GNC\x00\x63\x00\x00\x00")

    for bad in (empty_f, bad_magic, bad_mode, tmp / "nonexistent.gnc"):
        for subcmd in (["d", str(bad), str(tmp / "x.fa")], ["stats", str(bad)], ["list", str(bad)], ["sfs", str(bad)], ["tree", str(bad)]):
            run_must_fail_cleanly([gnc, *subcmd])

    # 4B. Truncated archive sweep on BOTH Mode 1 and Mode 2 (must fail cleanly, NEVER segfault!)
    for label, arc in (("m1", arc_m1), ("m2", arc_m2)):
        raw = arc.read_bytes()
        cut_points = sorted({1, 4, 5, 6, 8, 12, 20, 40, len(raw) // 4, len(raw) // 2, len(raw) - 5, len(raw) - 1})
        for cp in cut_points:
            if cp <= 0 or cp >= len(raw):
                continue
            tf = tmp / f"trunc_{label}_{cp}.gnc"
            tf.write_bytes(raw[:cp])
            run_must_fail_cleanly([gnc, "d", str(tf), str(tmp / "t.fa")])

    # 4C. Invalid CLI flags / out-of-range parameters
    run_must_fail_cleanly([gnc, "search", str(arc_m2), "ACGT", "-d", "3"])
    run_must_fail_cleanly([gnc, "pcr", str(arc_m2), "ACGT", "TGCA", "-d", "5"])
    run_must_fail_cleanly([gnc, "window", str(arc_m2), "--size", "0"])
    run_must_fail_cleanly([gnc, "slice", str(arc_m2), "999"])
    run_must_fail_cleanly([gnc, "subset", str(arc_m2), "0,999", str(tmp / "x.gnc")])
    run_must_fail_cleanly([gnc, "regions", str(arc_m2), "--type", "invalid_type"])
    print("  [PASS] 4. Negative, truncated-prefix, bad-magic, and invalid-CLI robustness (0 crashes)")


# -----------------------------------------------------------------------------
# 5. Randomized Property-Based Fuzzing (30 Diverse Random Genomes)
# -----------------------------------------------------------------------------
def test_randomized_fuzz(gnc: str, tmp: Path, trials: int = 30) -> None:
    rng = random.Random(424242)
    for t in range(trials):
        mode_kind = t % 3  # 0=aligned, 1=unaligned pangenome w/ indels+RC, 2=divergent/IUPAC
        if mode_kind == 0:
            m = rng.choice([2, 5, 16, 33, 66])
            n = rng.randint(150, 2200)
            root = [rng.choice("ACGT") for _ in range(n)]
            seqs = [list(root) for _ in range(m)]
            n_mut = rng.randint(0, max(1, n // 20))
            for _ in range(n_mut):
                p = rng.randrange(n)
                alt = rng.choice("ACGTN")
                k = rng.randint(1, m - 1)
                for si in rng.sample(range(1, m), k):
                    seqs[si][p] = alt
            seq_strs = ["".join(x) for x in seqs]
        elif mode_kind == 1:
            m = rng.randint(2, 8)
            L = rng.randint(300, 3500)
            ref = "".join(rng.choice("ACGT") for _ in range(L))
            seq_strs = [ref]
            for _ in range(m - 1):
                s = list(ref)
                for _ in range(rng.randint(1, max(2, L // 40))):
                    s[rng.randrange(len(s))] = rng.choice("ACGT")
                ss = "".join(s)
                if len(ss) > 200 and rng.random() < 0.6:
                    a = rng.randint(20, len(ss) - 120)
                    b = a + rng.randint(40, 100)
                    ss = ss[:a] + revcomp(ss[a:b]) + ss[b:]
                if len(ss) > 100 and rng.random() < 0.7:
                    pos = rng.randint(10, len(ss) - 30)
                    if rng.random() < 0.5:
                        ss = ss[:pos] + "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 50))) + ss[pos:]
                    else:
                        ss = ss[:pos] + ss[pos + rng.randint(1, 25) :]
                seq_strs.append(ss)
        else:
            m = rng.randint(1, 6)
            seq_strs = ["".join(rng.choice("ACGTNRYSWKM") for _ in range(rng.randint(10, 1800))) for _ in range(m)]

        arc = assert_lossless(gnc, tmp, seq_strs, f"fuzz_{t}", flags_list=[["--max"] if t % 2 == 0 else []])
        # Exercise zero-decode commands on EVERY fuzz archive
        ls_rows = run_ok([gnc, "list", str(arc)]).splitlines()
        assert len(ls_rows) == len(seq_strs) + 1
        assert [int(r.split("\t")[1]) for r in ls_rows[1:]] == [len(s) for s in seq_strs]

        st = json.loads(run_ok([gnc, "stats", str(arc)]))
        assert st["num_records"] == len(seq_strs)
        assert st["total_bases"] == sum(len(s) for s in seq_strs)

        sfs = json.loads(run_ok([gnc, "sfs", str(arc)]))
        assert sfs["zero_bma_decode"] is True

        # Verify zero-BMA window vs --with-gc on Mode 1/3 fuzz archives
        if st["archive_mode"] != "aligned_carrier_panel":
            w0 = tmp / f"fw0_{t}.tsv"
            w1 = tmp / f"fw1_{t}.tsv"
            run_ok([gnc, "window", str(arc), "--size", "250", "--step", "250", "--out", str(w0)])
            run_ok([gnc, "window", str(arc), "--size", "250", "--step", "250", "--with-gc", "--out", str(w1)])
            l0, l1 = w0.read_text().splitlines(), w1.read_text().splitlines()
            assert len(l0) == len(l1)
            for a, b in zip(l0[1:], l1[1:]):
                assert a.split("\t")[4:] == b.split("\t")[4:]

        # Verify random slice
        ridx = rng.randrange(len(seq_strs))
        s0 = rng.randrange(len(seq_strs[ridx]))
        s1 = rng.randint(s0, len(seq_strs[ridx]))
        got_sl = run_ok([gnc, "slice", str(arc), str(ridx), str(s0), str(s1)]).splitlines()[1]
        assert got_sl == seq_strs[ridx][s0:s1]

    print(f"  [PASS] 5. Randomized property-based fuzzing ({trials} diverse trials): 100% lossless + zero-decode verified")


# -----------------------------------------------------------------------------
# 6. Degenerate FASTA, M=1 All-Commands, >520KB rec0 Self-Repeat, Mode 3 All-Ops & qbench
# -----------------------------------------------------------------------------
def test_degenerate_m1_rec0_mode3_and_qbench(gnc: str, tmp: Path) -> None:
    rng = random.Random(7777)
    s0 = "".join(rng.choice("ACGT") for _ in range(2000))
    s1_l = list(s0)
    for pos in (100, 300, 700, 1200):
        s1_l[pos] = "G" if s1_l[pos] != "G" else "A"
    s1 = "".join(s1_l)

    # 6A. Degenerate FASTA files (0-byte, header-only, mixed empty, two-empty)
    for name, content in [
        ("empty.fa", ""),
        ("hdr_only.fa", ">empty\n"),
        ("mixed_empty.fa", ">a\n\n>b\nACGTACGTACGT\n"),
        ("two_empty.fa", ">a\n\n>b\n\n"),
    ]:
        fa = tmp / name
        fa.write_text(content)
        arc = tmp / f"{name}.gnc"
        dec = tmp / f"{name}.dec.fa"
        run_ok([gnc, "c", str(fa), str(arc)])
        run_ok([gnc, "d", str(arc), str(dec)])
        exp_seqs = read_fasta_seqs(fa)
        assert read_fasta_seqs(dec) == exp_seqs, f"Degenerate FASTA lossless failed for {name}"
        for sub in (
            ["list", str(arc)],
            ["stats", str(arc)],
            ["sfs", str(arc)],
            ["window", str(arc), "--size", "10", "--step", "10"],
            ["window", str(arc), "--size", "10", "--step", "10", "--with-gc"],
            ["regions", str(arc), "--type", "inversions"],
            ["regions", str(arc), "--type", "conserved"],
            ["regions", str(arc), "--type", "hotspots"],
            ["vcf", str(arc)],
            ["dist", str(arc)],
            ["tree", str(arc)],
            ["consensus", str(arc)],
            ["search", str(arc), "ACGT", "-d", "1", "--rc"],
            ["pcr", str(arc), "ACGT", "TGCA", "-d", "0"],
        ):
            run_ok([gnc, *sub])

    # 6B. M=1 single-record Mode 1 archive across all 14 commands
    arc1 = assert_lossless(gnc, tmp, [s0], "single_rec_m1")
    assert run_ok([gnc, "tree", str(arc1)]).strip() == "S0;"
    assert json.loads(run_ok([gnc, "sfs", str(arc1)]))["segregating_sites"] == 0
    assert json.loads(run_ok([gnc, "dist", str(arc1)]))["pairs"] == 0
    bed1 = tmp / "m1.bed"
    bed1.write_text("C\t50\t90\tr1\t0\t+\nC\t200\t240\tr2\t0\t-\n")
    bo1 = tmp / "m1_bed.fa"
    run_ok([gnc, "bed", str(arc1), str(bed1), "--rec", "0", "--out", str(bo1)])
    assert read_fasta_seqs(bo1) == [s0[50:90], revcomp(s0[200:240])]
    assert run_ok([gnc, "slice", str(arc1), "0", "10", "50"]).splitlines()[1] == s0[10:50]
    run_ok([gnc, "subset", str(arc1), "0", str(tmp / "m1_sub.gnc")])

    # 6C. >520 KB single record exercising the rec0 self-repeat DAG threshold (>500 KB)
    blk = "".join(rng.choice("ACGT") for _ in range(120000))
    big_s0 = blk + "A" * 6000 + "ACGT" * 500 + blk[:80000] + revcomp(blk[:80000]) + "".join(rng.choice("ACGTN") for _ in range(250000))
    arc_big = assert_lossless(gnc, tmp, [big_s0], "big_rec0_selfrep", flags_list=[[], ["--max"]])
    st_big = json.loads(run_ok([gnc, "stats", str(arc_big)]))
    assert st_big["total_bases"] == len(big_s0)
    assert st_big["copy_fwd_bases"] > 50000 and st_big["inversion_rc_bases"] > 50000 and st_big["tandem_bases"] >= 5990
    assert run_ok([gnc, "slice", str(arc_big), "0", "124000", "125000"]).splitlines()[1] == big_s0[124000:125000]

    # 6D. Mode 3 Full-FASTA queried with ALL 14 compressed-domain commands
    fa3 = tmp / "m3_ops.fa"
    fa3.write_text(f">chrA_ref\n{s0}\n>chrA_alt\n{s1[:1850]}\n")
    fl3 = tmp / "m3_ops.list"
    fl3.write_text(f"{fa3}\n")
    arc3 = tmp / "m3_ops.gnc"
    run_ok([gnc, "cf", "-I", str(fl3), str(arc3)])
    ls3 = run_ok([gnc, "list", str(arc3)]).splitlines()
    assert len(ls3) == 3 and "chrA_ref" in ls3[1] and "chrA_alt" in ls3[2]
    assert json.loads(run_ok([gnc, "stats", str(arc3)]))["archive_mode"] == "full_fasta_synteny_dag"
    assert json.loads(run_ok([gnc, "sfs", str(arc3)]))["zero_bma_decode"] is True
    for sub in (
        ["window", str(arc3), "--size", "500", "--step", "500"],
        ["window", str(arc3), "--size", "500", "--step", "500", "--with-gc"],
        ["regions", str(arc3), "--type", "inversions"],
        ["regions", str(arc3), "--type", "islands"],
        ["regions", str(arc3), "--type", "conserved"],
        ["regions", str(arc3), "--type", "hotspots"],
        ["vcf", str(arc3)],
        ["dist", str(arc3)],
        ["tree", str(arc3)],
        ["consensus", str(arc3)],
        ["bed", str(arc3), str(bed1), "--rec", "0"],
        ["search", str(arc3), s0[150:170], "-d", "0", "--rc"],
        ["pcr", str(arc3), s0[150:170], revcomp(s0[450:470]), "-d", "0"],
        ["subset", str(arc3), "0,1", str(tmp / "m3_sub.gnc")],
    ):
        run_ok([gnc, *sub])
    assert run_ok([gnc, "slice", str(arc3), "1", "10", "60"]).splitlines()[1] == s1[10:60]

    # 6E. qbench (d=0, 1, 2) + search edge cases (empty, >L, ==L, lowercase, IUPAC, -Q with comments/blank lines)
    arc2 = assert_lossless(gnc, tmp, [s0, s1], "qbench_m2", flags_list=[["--max"]])
    qf_fa = tmp / "qb.fa"
    qf_fa.write_text(f">q1\n{s0[150:170]}\n>q2\n{s0[500:520]}\n")
    qf_txt = tmp / "qb_mixed.fa"
    qf_txt.write_text(f"# comment line\n\n>q1\n{s0[150:170]}\n>q2\n{s0[500:520]}\n")
    for d in (0, 1, 2):
        qb = json.loads(run_ok([gnc, "qbench", str(arc2), str(qf_fa), str(d)]))
        assert qb["queries"] == 2 and qb["total_occ"] >= 4
    assert json.loads(run_ok([gnc, "search", str(arc2), "", "-d", "0"]))["total_occurrences"] == 0
    assert json.loads(run_ok([gnc, "search", str(arc2), "A" * 3000, "-d", "0"]))["total_occurrences"] == 0
    assert json.loads(run_ok([gnc, "search", str(arc2), s0, "-d", "0"]))["total_occurrences"] == 1
    assert json.loads(run_ok([gnc, "search", str(arc2), s0[150:170].lower(), "-d", "0"]))["total_occurrences"] == 2
    assert json.loads(run_ok([gnc, "search", str(arc2), "ACGTNNNNACGT", "-d", "1"]))["d"] == 1
    qb_res = json.loads(run_ok([gnc, "search", str(arc2), "-Q", str(qf_fa), "-d", "0", "--rc"]))
    assert qb_res["queries"] == 2 and qb_res["results"][0]["fwd_occ"] == 2
    run_must_fail_cleanly([gnc, "search", str(arc2), "-Q", str(qf_txt), "-d", "0"])

    print("  [PASS] 6. Degenerate FASTA, M=1 all-14-ops, >520KB rec0 self-repeat, Mode 3 all-ops, qbench & search edges")


# -----------------------------------------------------------------------------
# 7. Deep Every-Byte Header & Bit-Flip Corruption Fuzzing (Mode 1, Mode 2, Mode 3)
# -----------------------------------------------------------------------------
def test_deep_header_and_bitflip_corruption(gnc: str, tmp: Path) -> None:
    rng = random.Random(314159)
    s0 = "".join(rng.choice("ACGT") for _ in range(1600))
    s1 = list(s0)
    for p in (50, 200, 600):
        s1[p] = "T" if s1[p] != "T" else "C"
    s1_str = "".join(s1)

    arc_m1 = assert_lossless(gnc, tmp, [s0, s1_str[:1450]], "deep_m1", flags_list=[["--max"]])
    arc_m2 = assert_lossless(gnc, tmp, [s0, s1_str, s0], "deep_m2", flags_list=[["--max"]])
    fa3 = tmp / "deep_m3.fa"
    fa3.write_text(f">r0\n{s0}\n>r1\n{s1_str[:1450]}\n")
    fl3 = tmp / "deep_m3.list"
    fl3.write_text(f"{fa3}\n")
    arc_m3 = tmp / "deep_m3.gnc"
    run_ok([gnc, "cf", "-I", str(fl3), str(arc_m3)])

    total_invocations = 0
    for label, path in (("Mode1", arc_m1), ("Mode2", arc_m2), ("Mode3", arc_m3)):
        raw = bytearray(path.read_bytes())
        mutants = []
        # Mutate EVERY header byte [0..min(48, len)) with 0xFF, 0x00, XOR 0x01, XOR 0x80
        for idx in range(min(48, len(raw))):
            for val in (0xFF, 0x00, raw[idx] ^ 0x01, raw[idx] ^ 0x80):
                c = bytearray(raw)
                c[idx] = val
                mutants.append(c)
        # Plus 30 random multi-byte bit-flips and random prefix truncations
        for t in range(30):
            c = bytearray(raw)
            if t < 15:
                c = c[: rng.randrange(len(c))]
            else:
                for _ in range(3):
                    p = rng.randrange(len(c))
                    c[p] ^= rng.randint(1, 255)
            mutants.append(c)

        cf = tmp / f"mut_{label}.gnc"
        out_fa = tmp / f"mut_{label}.fa"
        out_df = tmp / f"mut_{label}_df"
        for mi, mbytes in enumerate(mutants):
            cf.write_bytes(bytes(mbytes))
            dec_cmd = [gnc, "df", str(cf), str(out_df)] if label == "Mode3" else [gnc, "d", str(cf), str(out_fa)]
            run_no_crash(dec_cmd)
            run_no_crash([gnc, "list", str(cf)])
            run_no_crash([gnc, "stats", str(cf)])
            total_invocations += 3
            # Also exercise remaining compressed-domain commands on a deterministic stride
            if mi % 8 == 0:
                for op in ("sfs", "window", "vcf", "dist", "tree", "qc", "pangenome", "cluster", "ld", "verify", "paf", "ani"):
                    run_no_crash([gnc, op, str(cf)])
                    total_invocations += 1

    print(f"  [PASS] 7. Deep every-byte header & bit-flip corruption across Mode 1/2/3 ({total_invocations} calls, 0 crashes/UB)")


# -----------------------------------------------------------------------------
# 8. Ground-Truth Tests for Extended Tier-0 Zero-Decode Commands:
#    qc, pangenome, cluster, fst, ld, markers (Mode 1, Mode 2, Mode 3 + edges!)
# -----------------------------------------------------------------------------
def test_extended_tier0_zero_decode_suite(gnc: str, tmp: Path) -> None:
    rng = random.Random(202612)

    # 8A. gnc qc: exact N50, L50, N90, L90, auN on known contig lengths + per-file Mode 3 QC
    lens = [1000, 800, 600, 400, 200]  # total=3000, half=1500 -> N50=800, L50=2; 90%=2700 -> N90=400, L90=4
    seqs_qc = ["".join(rng.choice("ACGT") for _ in range(l)) for l in lens]
    arc_qc = assert_lossless(gnc, tmp, seqs_qc, "qc_known")
    qc_tsv = tmp / "qc_known.tsv"
    qc_j = json.loads(run_ok([gnc, "qc", str(arc_qc), "--out", str(qc_tsv)]))
    assert qc_j["zero_bma_decode"] is True
    assert qc_j["total_bases"] == 3000 and qc_j["num_records"] == 5
    assert qc_j["N50"] == 800 and qc_j["L50"] == 2
    assert qc_j["N90"] == 400 and qc_j["L90"] == 4
    exp_aun = sum(l * l for l in lens) / 3000.0
    assert abs(qc_j["auN"] - exp_aun) < 0.05
    assert len(qc_tsv.read_text().splitlines()) == 6

    # Mode 3 per-file QC
    f_a = tmp / "asmA.fa"
    f_b = tmp / "asmB.fa"
    f_a.write_text(f">a1\n{seqs_qc[0]}\n>a2\n{seqs_qc[3]}\n")
    f_b.write_text(f">b1\n{seqs_qc[1]}\n>b2\n{seqs_qc[2]}\n")
    fl_qc = tmp / "qc_files.txt"
    fl_qc.write_text(f"{f_a}\n{f_b}\n")
    arc_qc3 = tmp / "qc_m3.gnc"
    run_ok([gnc, "cf", "-I", str(fl_qc), str(arc_qc3)])
    qc3_tsv = tmp / "qc3.tsv"
    qc3_j = json.loads(run_ok([gnc, "qc", str(arc_qc3), "--out", str(qc3_tsv)]))
    assert qc3_j["num_files"] == 2 and qc3_j["num_records"] == 4
    qc3_rows = qc3_tsv.read_text().splitlines()
    assert len(qc3_rows) == 3 and "asmA.fa\t2\t1400\t1000\t1" in qc3_rows[1] and "asmB.fa\t2\t1400\t800\t1" in qc3_rows[2]

    # 8B. gnc pangenome: open pan-genome (growing novel islands -> gamma > 0.05) vs closed aligned panel (gamma == 0)
    core = "".join(rng.choice("ACGT") for _ in range(3000))
    open_seqs = [core]
    for r in range(1, 8):
        isl = "".join(rng.choice("ACGT") for _ in range(900))
        open_seqs.append(core + isl)
    arc_open = assert_lossless(gnc, tmp, open_seqs, "pg_open", flags_list=[["--max"]])
    pg_tsv = tmp / "pg_open.tsv"
    pg_o = json.loads(run_ok([gnc, "pangenome", str(arc_open), "--out", str(pg_tsv)]))
    assert pg_o["zero_bma_decode"] is True
    assert pg_o["heaps_gamma"] > 0.25 and pg_o["openness"] == "open"
    assert pg_o["accessory_bases"] > 5000 and len(pg_tsv.read_text().splitlines()) == 9

    # 8C. Ground-truth 2-clade + recombinant panel for cluster, fst, ld, markers (BOTH Mode 2 AND Mode 1!)
    # 8 samples of length 4000:
    #   Clade A = {0, 1, 2, 3}, Clade B = {4, 5, 6, 7}
    #   - 20 FIXED differences separating Clade B from Clade A at pos 200, 220, ..., 580 (perfect markers, Fst=1.0, r^2=1.0!)
    #   - 2 private polymorphisms inside Clade A (S1 at pos 1000, S2 at pos 1050)
    #   - 2 private polymorphisms inside Clade B (S5 at pos 1200, S6 at pos 1250)
    #   - 2 shared polymorphisms (S2,S3,S6,S7 at pos 2000 & 2050 -> orthogonal to clade split, r^2=0 with fixed SNPs!)
    base = list("".join(rng.choice("ACGT") for _ in range(4000)))
    panel = [list(base) for _ in range(8)]
    fixed_pos = [200 + 20 * k for k in range(20)]
    for p in fixed_pos:
        alt = "G" if base[p] != "G" else "A"
        for s in (4, 5, 6, 7):
            panel[s][p] = alt
    # Private SNPs
    panel[1][1000] = "T" if base[1000] != "T" else "C"
    panel[2][1050] = "T" if base[1050] != "T" else "C"
    panel[5][1200] = "C" if base[1200] != "C" else "G"
    panel[6][1250] = "C" if base[1250] != "C" else "G"
    # Shared orthogonal SNPs (S2,S3 in A and S6,S7 in B)
    for p in (2000, 2050):
        alt = "A" if base[p] != "A" else "T"
        for s in (2, 3, 6, 7):
            panel[s][p] = alt

    panel_m2 = ["".join(x) for x in panel]
    # Unaligned Mode 1 twin (add small unique tail to sample 7 so Mode 1 Synteny-DAG is forced, plus an RC inversion!)
    panel_m1 = list(panel_m2)
    panel_m1[7] = panel_m1[7][:3000] + revcomp(panel_m1[7][3000:3600]) + panel_m1[7][3600:] + "ACGTACGTACGTACGTACGTACGTACGT"

    arc_m2 = assert_lossless(gnc, tmp, panel_m2, "tier0_m2", flags_list=[["--max", "--aligned"]])
    arc_m1 = assert_lossless(gnc, tmp, panel_m1, "tier0_m1", flags_list=[["--max"]])

    for label, arc in (("Mode2", arc_m2), ("Mode1", arc_m1)):
        # gnc cluster: at threshold=5, Clade A {0..3} and Clade B {4..7} must form EXACTLY 2 clusters of size 4!
        cl_tsv = tmp / f"cl_{label}.tsv"
        cl = json.loads(run_ok([gnc, "cluster", str(arc), "--threshold", "5", "--out", str(cl_tsv)]))
        assert cl["zero_bma_decode"] is True
        assert cl["num_clusters"] == 2 and cl["largest_cluster"] == 4 and cl["num_singletons"] == 0
        c_sets = {tuple(c["members"]) for c in cl["clusters"]}
        assert c_sets == {(0, 1, 2, 3), (4, 5, 6, 7)}, f"Cluster mismatch on {label}: {c_sets}"
        assert len(cl_tsv.read_text().splitlines()) == 9

        # At threshold=0, only identical pairs (0,1? no S1 has 1 SNP) -> S0 alone, etc., >=4 clusters
        cl0 = json.loads(run_ok([gnc, "cluster", str(arc), "--threshold", "0"]))
        assert cl0["num_clusters"] >= 5

        # gnc fst: Clade A vs Clade B -> 20 fixed diffs, 2 shared poly, 2 priv1, 2 priv2, high Hudson Fst (>0.85)
        fst_tsv = tmp / f"fst_{label}.tsv"
        fj = json.loads(run_ok([gnc, "fst", str(arc), "--pop1", "0,1,2,3", "--pop2", "4,5,6,7", "--win", "1000", "--out", str(fst_tsv)]))
        assert fj["zero_bma_decode"] is True
        assert fj["fixed_differences"] == 20, f"{label} fixed_diffs={fj['fixed_differences']}"
        assert fj["shared_polymorphisms"] == 2, f"{label} shared={fj['shared_polymorphisms']}"
        assert fj["private_pop1"] == 2 and fj["private_pop2"] == 2, f"{label} priv={fj}"
        assert fj["hudson_fst"] > 0.85, f"{label} fst={fj['hudson_fst']}"
        # Window [0, 1000) contains ONLY the 20 fixed diffs -> window Hudson Fst MUST be exactly 1.000000!
        fst_rows = fst_tsv.read_text().splitlines()
        assert len(fst_rows) == 5
        w0_cols = fst_rows[1].split("\t")
        assert int(w0_cols[4]) == 20 and abs(float(w0_cols[5]) - 1.0) < 1e-5

        # gnc ld: 20 fixed SNPs (20bp apart) have perfect r^2 = 1.0 in bin 1-100 & 101-500!
        ld_tsv = tmp / f"ld_{label}.tsv"
        lj = json.loads(run_ok([gnc, "ld", str(arc), "--max-dist", "5000", "--min-maf", "0.2", "--out", str(ld_tsv)]))
        assert lj["zero_bma_decode"] is True
        assert lj["sites_filtered"] == 22  # 20 fixed (MAF 0.5) + 2 shared (MAF 0.5); 4 singletons (MAF 0.125) filtered out!
        bin_map = {b["bin"]: b for b in lj["bins"]}
        assert abs(bin_map["1-100"]["mean_r2"] - 1.0) < 1e-6 and abs(bin_map["1-100"]["mean_dprime"] - 1.0) < 1e-6
        # Cross pairs between fixed (200..580) and shared (2000, 2050) fall in 501-2000 -> r^2 = 0.0 -> overall < 1.0!
        assert 0.5 < lj["overall_mean_r2"] < 0.99
        assert len(ld_tsv.read_text().splitlines()) >= 3

        # gnc markers: --group 4,5,6,7 with --min-sens 1.0 --min-spec 1.0 must find EXACTLY the 20 fixed clade-B markers!
        mk_tsv = tmp / f"mk_{label}.tsv"
        mj = json.loads(run_ok([gnc, "markers", str(arc), "--group", "4,5,6,7", "--min-sens", "1.0", "--min-spec", "1.0", "--out", str(mk_tsv)]))
        assert mj["zero_bma_decode"] is True
        assert mj["diagnostic_markers"] == 20 and mj["perfect_markers"] == 20
        mk_pos = sorted(int(r.split("\t")[0]) for r in mk_tsv.read_text().splitlines()[1:])
        assert mk_pos == fixed_pos

    # 8D. Negative CLI validation for new Tier-0 commands
    run_must_fail_cleanly([gnc, "fst", str(arc_m2), "--pop1", "0,1", "--pop2", "1,2"])  # overlapping pops
    run_must_fail_cleanly([gnc, "fst", str(arc_m2), "--pop1", "0,99", "--pop2", "2,3"])  # out of range
    run_must_fail_cleanly([gnc, "fst", str(arc_m2), "--pop1", "0,1", "--pop2", "2,3", "--win", "0", "--out", str(tmp / "x.tsv")])
    run_must_fail_cleanly([gnc, "ld", str(arc_m2), "--max-dist", "0"])
    run_must_fail_cleanly([gnc, "ld", str(arc_m2), "--min-maf", "0.9"])
    run_must_fail_cleanly([gnc, "markers", str(arc_m2), "--group", "0,1,2,3,4,5,6,7"])  # no background samples
    run_must_fail_cleanly([gnc, "markers", str(arc_m2), "--group", "0,1", "--min-sens", "1.5"])

    print("  [PASS] 8. Extended Tier-0 zero-decode ground truth (qc, pangenome, cluster, fst, ld, markers on Mode 1/2/3)")


# -----------------------------------------------------------------------------
# 9. Production Industry Features: --version, verify, stdin/stdout '-', .fa.gz/.bgz,
#    real Mode-3 sample names, --meta TSV, append, paf, ani, and Fisher GWAS!
# -----------------------------------------------------------------------------
def test_industry_production_features(gnc: str, tmp: Path) -> None:
    rng = random.Random(88888)
    # 9A. --version
    assert run_ok([gnc, "--version"]).strip() == "gnc 1.0.0"

    # 9B. Transparent .fa.gz + multi-member gzip (.bgz) + UNIX stdin/stdout ('-') piping!
    s_base = list("".join(rng.choice("ACGT") for _ in range(3000)))
    panel = [list(s_base) for _ in range(12)]
    fixed_pos = [150 + 30 * k for k in range(15)]
    for p in fixed_pos:
        alt = "G" if s_base[p] != "G" else "A"
        for s in range(6, 12):
            panel[s][p] = alt
    seqs = ["".join(x) for x in panel]

    fa_gz = tmp / "in_multi.fa.gz"
    # Concatenate two gzip members (simulating BGZF multi-member stream!)
    part1 = "".join(f">seq{i}\n{seqs[i]}\n" for i in range(6)).encode()
    part2 = "".join(f">seq{i}\n{seqs[i]}\n" for i in range(6, 12)).encode()
    fa_gz.write_bytes(gzip.compress(part1) + gzip.compress(part2))

    arc_gz = tmp / "from_gz.gnc"
    run_ok([gnc, "c", "--max", "--aligned", str(fa_gz), str(arc_gz)])
    # Pipe .fa.gz bytes via stdin '-' -> archive on stdout '-' -> decode via stdin '-' -> FASTA on stdout '-'
    p_enc = subprocess.run([gnc, "c", "-", "-"], input=fa_gz.read_bytes(), capture_output=True, check=True)
    p_dec = subprocess.run([gnc, "d", "-", "-"], input=p_enc.stdout, capture_output=True, check=True)
    piped_seqs = [l.strip() for l in p_dec.stdout.decode().splitlines() if l.strip() and not l.startswith(">")]
    assert piped_seqs == seqs, "UNIX stdin/stdout gzip streaming round-trip failed!"

    # 9C. gnc verify: identical canonical content SHA-256 across --max and default, rejects corrupt
    arc_def = tmp / "from_gz_def.gnc"
    arc_def.write_bytes(p_enc.stdout)
    v1 = json.loads(run_ok([gnc, "verify", str(arc_gz)]))
    v2 = json.loads(run_ok([gnc, "verify", str(arc_def)]))
    assert v1["valid"] is True and v1["content_sha256"] == v2["content_sha256"] and len(v1["content_sha256"]) == 64
    bad_arc = tmp / "bad_verify.gnc"
    raw_b = bytearray(arc_gz.read_bytes())
    raw_b[-3] ^= 0xFF
    bad_arc.write_bytes(bytes(raw_b))
    run_must_fail_cleanly([gnc, "verify", str(bad_arc)])

    # 9D. Real Mode-3 sample names across dist, tree, vcf, cluster, paf, ani, slice, subset + --meta TSV!
    names = [f"Iso{i:02d}" for i in range(12)]
    m3_fa = tmp / "named_cohort.fa"
    # Give Iso11 an inversion + extra tail so Mode-3 Synteny-DAG has both '+' and '-' PAF blocks!
    seqs_m3 = list(seqs)
    seqs_m3[11] = seqs_m3[11][:2000] + revcomp(seqs_m3[11][2000:2600]) + seqs_m3[11][2600:] + "ACGT" * 20
    m3_fa.write_text("".join(f">{names[i]} description_ignored\n{seqs_m3[i]}\n" for i in range(12)))
    fl3 = tmp / "m3_named.list"
    fl3.write_text(f"{m3_fa}\n")
    arc_m3 = tmp / "named_m3.gnc"
    run_ok([gnc, "cf", "--max", "-I", str(fl3), str(arc_m3)])

    nwk_named = run_ok([gnc, "tree", str(arc_m3)])
    assert "Iso00:" in nwk_named and "Iso11:" in nwk_named
    vcf_named = run_ok([gnc, "vcf", str(arc_m3)])
    assert "\tIso00\t" in vcf_named and "\tIso11" in vcf_named
    dist_tsv = tmp / "dist_named.tsv"
    run_ok([gnc, "dist", str(arc_m3), "--out", str(dist_tsv)])
    assert dist_tsv.read_text().splitlines()[0].startswith("sample\tIso00\tIso01")

    # Name-based slice & subset!
    sl_out = run_ok([gnc, "slice", str(arc_m3), "Iso06", "140", "170"]).splitlines()
    assert sl_out[0] == ">Iso06:140-170" and sl_out[1] == seqs_m3[6][140:170]
    sub_named = tmp / "sub_named.gnc"
    run_ok([gnc, "subset", str(arc_m3), "Iso00,Iso06", str(sub_named)])
    assert json.loads(run_ok([gnc, "stats", str(sub_named)]))["num_records"] == 2

    # 9E. Zero-decode PAF export (verifying '+' and '-' strands and 12+ PAF columns!)
    paf_out = tmp / "synteny.paf"
    paf_j = json.loads(run_ok([gnc, "paf", str(arc_m3), "--min-len", "200", "--out", str(paf_out)]))
    assert paf_j["zero_bma_decode"] is True and paf_j["paf_blocks"] >= 11
    paf_lines = paf_out.read_text().splitlines()
    assert all(len(l.split("\t")) >= 13 and "NM:i:" in l for l in paf_lines)
    assert any("\t-\t" in l and l.startswith("Iso11\t") for l in paf_lines)

    # 9F. Zero-decode ANI% matrix (both Mode 2 and Mode 3!)
    for label, arc in (("Mode2", arc_gz), ("Mode3", arc_m3)):
        ani_tsv = tmp / f"ani_{label}.tsv"
        aj = json.loads(run_ok([gnc, "ani", str(arc), "--out", str(ani_tsv)]))
        assert aj["zero_bma_decode"] is True and aj["pairs"] == 66
        assert aj["pairs_ge_95pct"] == 66 and 99.0 < aj["min_ani_pct"] < 100.0
        assert len(ani_tsv.read_text().splitlines()) == 13

    # 9G. Metadata-driven fst, markers, and zero-decode exact Fisher GWAS (Mode 2 + Mode 3)!
    meta_p = tmp / "samples_meta.tsv"
    meta_p.write_text(
        "sample\tdrug_res\n"
        + "".join(f"{names[i]}\t{'MDR' if i >= 6 else 'Susc'}\n" for i in range(12))
    )
    meta_s = tmp / "samples_meta_s.tsv"
    meta_s.write_text(
        "sample\tdrug_res\n"
        + "".join(f"S{i}\t{'MDR' if i >= 6 else 'Susc'}\n" for i in range(12))
    )
    for label, arc, mp in (("Mode2", arc_gz, meta_s), ("Mode3", arc_m3, meta_p)):
        fj = json.loads(run_ok([gnc, "fst", str(arc), "--meta", str(mp), "--col", "drug_res", "--a", "Susc", "--b", "MDR"]))
        assert fj["fixed_differences"] == 15 and abs(fj["hudson_fst"] - 1.0) < 1e-5
        mj = json.loads(run_ok([gnc, "markers", str(arc), "--meta", str(mp), "--col", "drug_res", "--val", "MDR", "--min-sens", "1.0", "--min-spec", "1.0"]))
        assert mj["perfect_markers"] == 15
        gw_tsv = tmp / f"gwas_{label}.tsv"
        gj = json.loads(run_ok([gnc, "gwas", str(arc), "--meta", str(mp), "--col", "drug_res", "--case-val", "MDR", "--ctrl-val", "Susc", "--alpha", "0.05", "--out", str(gw_tsv)]))
        assert gj["zero_bma_decode"] is True
        assert gj["cases"] == 6 and gj["controls"] == 6
        assert gj["significant_fdr"] == 15 and gj["min_p_value"] < 0.005
        gw_rows = gw_tsv.read_text().splitlines()
        assert len(gw_rows) >= 16 and sorted(int(r.split("\t")[0]) for r in gw_rows[1:16]) == fixed_pos

    # 9H. Incremental append (appending gzipped extra genomes to an existing archive!)
    add_gz = tmp / "add.fa.gz"
    extra_seq = "".join(rng.choice("ACGT") for _ in range(3000))
    add_gz.write_bytes(gzip.compress(f">new1\n{seqs[0]}\n>new2\n{extra_seq}\n".encode()))
    app_arc = tmp / "appended.gnc"
    app_j = json.loads(run_ok([gnc, "append", str(arc_gz), str(add_gz), str(app_arc), "--max"]))
    assert app_j["prev_records"] == 12 and app_j["added_records"] == 2 and app_j["total_records"] == 14
    app_dec = tmp / "appended.dec.fa"
    run_ok([gnc, "d", str(app_arc), str(app_dec)])
    assert read_fasta_seqs(app_dec) == seqs + [seqs[0], extra_seq]

    print("  [PASS] 9. Industry production features (--version, verify, .fa.gz/BGZF, '-' pipes, real names, --meta, append, paf, ani, Fisher GWAS)")


# -----------------------------------------------------------------------------
# 10. Format Backward/Forward Compatibility, TLV Extensions, Exit Codes & Atomicity
# -----------------------------------------------------------------------------
def test_format_compat_and_best_practices(gnc: str, tmp: Path) -> None:
    def enc_vint(x: int) -> bytes:
        out = bytearray()
        while x >= 128:
            out.append((x & 127) | 128)
            x >>= 7
        out.append(x)
        return bytes(out)

    def dec_vint(b: bytes, pos: int) -> tuple[int, int]:
        x, shift = 0, 0
        while True:
            v = b[pos]
            pos += 1
            x |= (v & 127) << shift
            if v < 128:
                return x, pos
            shift += 7

    def unwrap_v1(raw: bytes) -> bytes:
        assert raw[:5] == b"GNC\x00\x10"
        pos = 7
        _, pos = dec_vint(raw, pos)  # incompat
        _, pos = dec_vint(raw, pos)  # compat
        elen, pos = dec_vint(raw, pos)
        pos += elen
        plen, pos = dec_vint(raw, pos)
        return raw[pos : pos + plen]

    def build_v1(payload: bytes, major: int = 1, minor: int = 0, incompat: int = 0, compat: int = 1, ext: bytes = b"") -> bytes:
        body = (
            b"GNC\x00\x10"
            + bytes([major, minor])
            + enc_vint(incompat)
            + enc_vint(compat)
            + enc_vint(len(ext))
            + ext
            + enc_vint(len(payload))
            + payload
        )
        if compat & 1:
            crc = zlib.crc32(body) & 0xFFFFFFFF
            body += struct.pack("<I", crc)
        return body

    rng = random.Random(10101)
    s0 = "".join(rng.choice("ACGT") for _ in range(1200))
    s1 = list(s0)
    s1[100] = "G" if s1[100] != "G" else "A"
    s1_str = "".join(s1)

    # 10A. Deterministic bit-exact encoding + canonical v1.0 container metadata
    fa = tmp / "det.fa"
    write_canon_fasta(fa, [s0, s1_str])
    a1, a2 = tmp / "det1.gnc", tmp / "det2.gnc"
    run_ok([gnc, "c", "--max", str(fa), str(a1)])
    run_ok([gnc, "c", "--max", str(fa), str(a2)])
    assert a1.read_bytes() == a2.read_bytes(), "Non-deterministic archive bytes!"
    vj = json.loads(run_ok([gnc, "verify", str(a1)]))
    assert vj["format_version"] == "1.0" and vj["container_type"] == "v1_container"
    assert vj["crc32_verified"] is True and vj["num_extensions"] == 0

    # Rebuild a one-span directory in each format independently of the writer.
    short = tmp / "short.fa"
    short.write_bytes(b">one\nACGT\n")
    indexed = tmp / "short.gnc"
    run_ok([gnc, "pack", "--index", str(short), str(indexed)])
    payload = unwrap_v1(indexed.read_bytes())
    directory = struct.pack("<QQQ", 4, 0, 1)
    legacy = bytes([1, 4, 1, 0, 0]) + directory + struct.pack("<II", 4, 2)
    block = bytes([2, 8, 1, 0, 0]) + directory + struct.pack("<QQ", 4, 0)
    # Forward stride, no substitution, source zero.
    query = [gnc, "faidx", "--zero-decode", str(indexed), "one:1-4"]
    narrow = bytes([3, 4, 1, 0, 0]) + directory + struct.pack("<II", 4, 0)
    wide = bytes([3]) + block[1:]
    tiny = bytes([3, 1, 1, 0, 0]) + directory + bytes([4, 0])
    small = bytes([3, 2, 1, 0, 0]) + directory + struct.pack("<HH", 4, 0)
    for tag, data in ((2, legacy), (3, block + bytes([98, 0])), (4, tiny + bytes([16])),
                      (4, small + bytes([16])), (4, narrow + bytes([16])), (4, wide + bytes([16]))):
        indexed.write_bytes(build_v1(payload, ext=enc_vint(tag) + enc_vint(len(data)) + data))
        assert run_ok(query) == ">one:1-4\nACGT\n"
    for suffix in (b"", b"\x80", bytes([130, 0]), bytes([98, 0, 0])):
        data = block + suffix
        indexed.write_bytes(build_v1(payload, ext=enc_vint(3) + enc_vint(len(data)) + data))
        assert subprocess.run(query, capture_output=True).returncode > 0

    for suffix in (b"", b"\x80", bytes([20]), bytes([16, 0]), bytes([18]), bytes([0, 98])):
        data = narrow + suffix
        indexed.write_bytes(build_v1(payload, ext=enc_vint(4) + enc_vint(len(data)) + data))
        assert subprocess.run(query, capture_output=True).returncode > 0

    # 10B. Backward compatibility: decode legacy unversioned Mode 1, Mode 2, AND Mode 3 (both pre-CRC32 & post-CRC32!)
    fa_m1 = tmp / "leg_m1.fa"
    write_canon_fasta(fa_m1, [s0, s1_str[:1050]])
    arc_m1 = tmp / "leg_m1.gnc"
    run_ok([gnc, "c", "--max", str(fa_m1), str(arc_m1)])

    fa_m3 = tmp / "leg_m3.fa"
    fa_m3.write_text(f">leg0\n{s0}\n>leg1\n{s1_str[:1050]}\n")
    fl3 = tmp / "leg_m3.list"
    fl3.write_text(f"{fa_m3}\n")
    arc_m3 = tmp / "leg_m3.gnc"
    run_ok([gnc, "cf", "--max", "-I", str(fl3), str(arc_m3)])

    for label, v1_arc, exp_seqs, is_m3 in (
        ("M1", arc_m1, [s0, s1_str[:1050]], False),
        ("M2", a1, [s0, s1_str], False),
        ("M3", arc_m3, [s0, s1_str[:1050]], True),
    ):
        inner = unwrap_v1(v1_arc.read_bytes())
        inner_crc = inner + struct.pack("<I", zlib.crc32(inner) & 0xFFFFFFFF)
        for sub, blob, exp_crc in (("nocrc", inner, False), ("withcrc", inner_crc, True)):
            lf = tmp / f"legacy_{label}_{sub}.gnc"
            lf.write_bytes(blob)
            lv = json.loads(run_ok([gnc, "verify", str(lf)]))
            assert lv["valid"] is True and lv["container_type"] == "legacy_raw" and lv["crc32_verified"] is exp_crc
            if is_m3:
                odir = tmp / f"legacy_df_{sub}"
                run_ok([gnc, "df", str(lf), str(odir)])
                assert (odir / "leg_m3.fa").read_text() == fa_m3.read_text()
            else:
                dec = tmp / f"legacy_{label}_{sub}.fa"
                run_ok([gnc, "d", str(lf), str(dec)])
                assert read_fasta_seqs(dec) == exp_seqs

    # 10C. Forward compatibility: future minor v1.5 + 2 unknown optional TLV extension blocks!
    inner_m2 = unwrap_v1(a1.read_bytes())
    tlv1 = enc_vint(42) + enc_vint(11) + b"future_meta"
    tlv2 = enc_vint(99) + enc_vint(4) + b"\xde\xad\xbe\xef"
    fut_minor = tmp / "future_v1_5.gnc"
    fut_minor.write_bytes(build_v1(inner_m2, major=1, minor=5, incompat=0, compat=1, ext=tlv1 + tlv2))
    vf = json.loads(run_ok([gnc, "verify", str(fut_minor)]))
    assert vf["valid"] is True and vf["format_version"] == "1.5" and vf["num_extensions"] == 2
    dec_f = tmp / "future_v1_5.fa"
    run_ok([gnc, "d", str(fut_minor), str(dec_f)])
    assert read_fasta_seqs(dec_f) == [s0, s1_str]
    assert json.loads(run_ok([gnc, "stats", str(fut_minor)]))["num_records"] == 2

    # 10D. Typed exit codes: exit 3 on future major / unknown incompat_flags; exit 2 on CRC32 / trailing garbage!
    fut_major = tmp / "future_v2_0.gnc"
    fut_major.write_bytes(build_v1(inner_m2, major=2, minor=0, incompat=0, compat=1))
    r_maj = subprocess.run([gnc, "verify", str(fut_major)], capture_output=True, text=True)
    assert r_maj.returncode == 3 and "upgrade GNC" in r_maj.stderr, f"Bad exit for v2.0: {r_maj.returncode} {r_maj.stderr}"

    fut_inc = tmp / "future_incompat.gnc"
    fut_inc.write_bytes(build_v1(inner_m2, major=1, minor=2, incompat=0x4, compat=1))
    r_inc = subprocess.run([gnc, "d", str(fut_inc), str(tmp / "x.fa")], capture_output=True, text=True)
    assert r_inc.returncode == 3 and "0x4" in r_inc.stderr and "upgrade GNC" in r_inc.stderr

    # CRC32 mismatch -> exit code 2
    bad_crc = bytearray(a1.read_bytes())
    bad_crc[-1] ^= 0x01
    bad_crc_f = tmp / "bad_crc.gnc"
    bad_crc_f.write_bytes(bytes(bad_crc))
    r_crc = subprocess.run([gnc, "verify", str(bad_crc_f)], capture_output=True, text=True)
    assert r_crc.returncode == 2 and "CorruptError" in r_crc.stderr

    # Trailing extra byte -> exit code 2
    trail_f = tmp / "trailing_garbage.gnc"
    trail_f.write_bytes(a1.read_bytes() + b"\x00")
    r_tr = subprocess.run([gnc, "verify", str(trail_f)], capture_output=True, text=True)
    assert r_tr.returncode == 2

    # 10E. Atomic in-place `gnc append arc.gnc extra.fa arc.gnc` (input == output path, zero leftover .tmp files!)
    inpl = tmp / "inplace.gnc"
    inpl.write_bytes(a1.read_bytes())
    extra_fa = tmp / "extra_inpl.fa"
    extra_fa.write_text(f">extra\n{s0}\n")
    aj = json.loads(run_ok([gnc, "append", str(inpl), str(extra_fa), str(inpl)]))
    assert aj["prev_records"] == 2 and aj["total_records"] == 3
    assert json.loads(run_ok([gnc, "verify", str(inpl)]))["num_records"] == 3
    assert not list(tmp.glob("inplace.gnc.gnc.tmp.*"))

    print("  [PASS] 10. Format backward/forward compat (legacy M1/M2/M3, v1.5 TLV, exit codes 2/3, determinism, atomic in-place append)")


def test_indexed_intervals(gnc: str, tmp: Path) -> None:
    rng = random.Random(1671)
    first, second = ("".join(rng.choices("ACGT", k=8000)) for _ in range(2))
    rows = [first, second, second[100:] + second[:100], first[::-1]]
    regions = [(2, 7990, 8000), (0, 1, 80), (1, 1, 8000), (2, 3, 63), (3, 600, 1010)]
    src, arc = tmp / "range.fa", tmp / "range.gnc"
    src.write_text("".join(f">S{i}\n{x}\n" for i, x in enumerate(rows)))
    requests = [f"S{i}:{a}-{b}" for i, a, b in regions]
    expected = []
    for name, (i, a, b) in zip(requests, regions):
        part = rows[i][a-1:b]
        expected.append(">" + name)
        expected.extend(part[j:j+60] for j in range(0, len(part), 60))
    for options in (["--aligned"], ["--no-panel"], ["--no-panel", "--index"]):
        run_ok([gnc, "c", *options, str(src), str(arc)])
        assert run_ok([gnc, "faidx", str(arc), *requests]).splitlines() == expected


def test_panel_stream_consistency(gnc: str, tmp: Path) -> None:
    """Full and compressed readers must agree even without a container CRC."""
    archive = tmp / "raw-panel.gnc"
    decoded = tmp / "raw-panel.fa"
    commands = ([gnc, "d", str(archive), str(decoded)], [gnc, "coverage", str(archive)])

    def panel(mask=b"\x01", count=b"\x01", gaps=b"\x00", exc=b"\x01\x00N", items=1):
        # A two-row, one-column panel. All sizes fit in one LEB128 byte.
        streams = [b"\0", b"\0", mask, count, gaps, bytes(5), exc]
        headers = b"".join(bytes((len(x), len(x), 0)) for x in streams)
        return b"GNC\0\x02" + bytes((2, 1, 1, items)) + headers + b"".join(streams)

    archive.write_bytes(panel())
    for cmd in commands:
        run_ok(cmd)
    assert read_fasta_seqs(decoded) == ["A", "N"]
    for bad in (panel(mask=b"\0"), panel(mask=b"\x81"), panel(mask=b"\x01\0"),
                panel(count=b"\0", items=0, gaps=b"", exc=b"\0"),
                panel(items=2, gaps=b"\0\0"), panel(count=b"\x01\0"),
                panel(gaps=b"\0\0"), panel(exc=b"\x01\0N\0"), panel(exc=b"\x01\0")):
        archive.write_bytes(bad)
        for cmd in commands:
            result = subprocess.run(cmd, capture_output=True)
            assert result.returncode > 0, (cmd, bad, result)
    print("  [PASS] Mode 2 stream consistency across both readers")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--fuzz-trials", type=int, default=30)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        test_codec_boundaries_and_edge_cases(args.bin, tmp)
        test_full_fasta_torture(args.bin, tmp)
        test_native_panel(args.bin, tmp)
        test_native_penalty(args.bin, tmp)
        test_mode2_word_boundaries_and_edge_ops(args.bin, tmp)
        test_indexed_intervals(args.bin, tmp)
        test_panel_stream_consistency(args.bin, tmp)
        test_corrupted_and_negative_inputs(args.bin, tmp)
        test_randomized_fuzz(args.bin, tmp, trials=args.fuzz_trials)
        test_degenerate_m1_rec0_mode3_and_qbench(args.bin, tmp)
        test_deep_header_and_bitflip_corruption(args.bin, tmp)
        test_extended_tier0_zero_decode_suite(args.bin, tmp)
        test_industry_production_features(args.bin, tmp)
        test_format_compat_and_best_practices(args.bin, tmp)
    print("\nALL EXHAUSTIVE, BOUNDARY, CORRUPTION & FUZZ TESTS PASSED!")


if __name__ == "__main__":
    main()
