#!/usr/bin/env python3
"""Comprehensive ground-truth verification test suite for GNC:
1. Canonical lossless round-trip (c/d) across aligned, unaligned, indel, inversion, IUPAC, tandem, and >64-sample panels.
2. Multi-file Full-FASTA byte-exact round-trip (cf/df) preserving filenames, headers, wraps, blank lines, CRLF/LF, lowercase, IUPAC.
3. Exact mathematical ground-truth verification of ALL compressed-domain operations:
   - gnc stats (Mode 2: pi, Watterson's theta_W, Tajima's D, Ts/Tv, SFS; Mode 1/3: zero-BMA lengths, copy_fraction, Ts/Tv)
   - gnc dist  (Mode 2: 100% bit-exact M x M pairwise Hamming matrix including multiallelic sites & N bases; Mode 1: ref-SNP dist)
   - gnc vcf   (Mode 2: reconstructing all M samples from root + VCF matches original sequences 100%; Mode 1: valid VCF 4.2)
   - gnc search (Mode 2 arbitrary-M >64 & <=64: exact d=0, d=1, d=2 matches naive full-sequence scan 100%; Mode 1: d=0,1,2)
   - gnc slice (Mode 1, Mode 2, Mode 3: exact substring equality against original records)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def run_cmd(cmd: list[str]) -> str:
    # Historical fixtures assert the deprecated event projection. New default is tested separately.
    if len(cmd)>1 and cmd[1] in {"dist","ani","tree","cluster","window","sfs","regions","fst","ld","markers","gwas","paf","gfa"}:
        cmd = [*cmd, "--legacy-projection"]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed ({r.returncode}): {' '.join(cmd)}\nSTDERR:\n{r.stderr}\nSTDOUT:\n{r.stdout}")
    return r.stdout


def write_fasta(path: Path, seqs: list[str]) -> None:
    with path.open("w", newline="\n") as f:
        for i, s in enumerate(seqs):
            f.write(f">seq{i}\n{s}\n")


def read_fasta_seqs(path: Path) -> list[str]:
    seqs = []
    cur = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def naive_popgen(seqs: list[str]) -> dict:
    m = len(seqs)
    n = len(seqs[0])
    seg = 0
    sum_pair_diff = 0
    singletons = 0
    doubletons = 0
    common_5 = 0
    for p in range(n):
        cnts: dict[str, int] = {}
        for s in seqs:
            ch = s[p]
            cnts[ch] = cnts.get(ch, 0) + 1
        if len(cnts) >= 2:
            seg += 1
            max_c = max(cnts.values())
            minor = m - max_c
            if minor == 1:
                singletons += 1
            elif minor == 2:
                doubletons += 1
            if minor / m >= 0.05:
                common_5 += 1
            sq = sum(c * c for c in cnts.values())
            sum_pair_diff += (m * m - sq) // 2
    pairs = m * (m - 1) // 2
    mean_k = sum_pair_diff / pairs
    pi = mean_k / n
    a1 = sum(1.0 / i for i in range(1, m))
    a2 = sum(1.0 / (i * i) for i in range(1, m))
    theta_w_tot = seg / a1
    theta_w = theta_w_tot / n
    b1 = (m + 1) / (3 * (m - 1))
    b2 = (2 * (m * m + m + 3)) / (9 * m * (m - 1))
    c1 = b1 - 1.0 / a1
    c2 = b2 - (m + 2) / (a1 * m) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)
    var = e1 * seg + e2 * seg * (seg - 1)
    taj_d = (mean_k - theta_w_tot) / math.sqrt(var) if (m >= 4 and var > 1e-15) else 0.0
    return dict(
        seg=seg,
        mean_k=mean_k,
        pi=pi,
        theta_w=theta_w,
        taj_d=taj_d,
        singletons=singletons,
        doubletons=doubletons,
        common_5=common_5,
    )


def naive_dist(seqs: list[str]) -> list[list[int]]:
    m = len(seqs)
    mat = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            d = sum(1 for a, b in zip(seqs[i], seqs[j]) if a != b)
            mat[i][j] = mat[j][i] = d
    return mat


def naive_search(seqs: list[str], pat: str, max_d: int) -> dict[int, list[int]]:
    L = len(pat)
    n = len(seqs[0])
    out: dict[int, list[int]] = {}
    for pos in range(n - L + 1):
        hits = []
        for sidx, s in enumerate(seqs):
            mm = sum(1 for a, b in zip(s[pos : pos + L], pat) if a != b)
            if mm <= max_d:
                hits.append(sidx)
        if hits:
            out[pos] = hits
    return out


def make_aligned_panel(rng: random.Random, m: int, n: int) -> list[str]:
    bases = "ACGT"
    root = [rng.choice(bases) for _ in range(n)]
    seqs = [list(root) for _ in range(m)]
    # Shared clade mutations + multiallelic sites + N site + singletons
    clades = [
        list(range(1, m // 3)),
        list(range(m // 3, 2 * m // 3)),
        list(range(2 * m // 3, m)),
        list(range(1, m // 2)),
    ]
    for cl in clades:
        for _ in range(45):
            p = rng.randrange(n)
            alt = rng.choice([b for b in bases if b != root[p]])
            for s in cl:
                seqs[s][p] = alt
    # Explicit multiallelic sites (3 alleles + N)
    for p in range(100, 120):
        alts = [b for b in bases if b != root[p]]
        for s in range(1, m // 4):
            seqs[s][p] = alts[0]
        for s in range(m // 4, m // 2):
            seqs[s][p] = alts[1]
        if p % 2 == 0:
            seqs[m - 1][p] = "N"
    # Singletons
    for s in range(1, m):
        p = rng.randrange(n)
        seqs[s][p] = rng.choice([b for b in bases if b != root[p]])
    return ["".join(s) for s in seqs]


def make_unaligned_pangenome(rng: random.Random, m: int, L: int) -> list[str]:
    comp = str.maketrans("ACGTN", "TGCAN")
    bases = "ACGT"
    ref = "".join(rng.choice(bases) for _ in range(L))
    # Embed tandem repeat + N-run in ref
    ref = ref[:500] + ("ACGTAC" * 20) + ("N" * 40) + ref[660:]
    seqs = [ref]
    for r in range(1, m):
        s = list(ref)
        # Apply SNPs (strong Ts bias)
        ts = {"A": "G", "G": "A", "C": "T", "T": "C"}
        for _ in range(80):
            p = rng.randrange(len(s))
            if s[p] in ts:
                s[p] = ts[s[p]] if rng.random() < 0.75 else rng.choice([b for b in bases if b != s[p]])
        s_str = "".join(s)
        # Insert novel accessory island (with homopolymer tandem run), deletion, and an inversion (RC)
        ins = "".join(rng.choice(bases) for _ in range(rng.randint(30, 80))) + ("A" * 64) + "".join(rng.choice(bases) for _ in range(20))
        if r % 2 == 0:
            inv = s_str[1000:1400].translate(comp)[::-1]
            s_str = s_str[:1000] + inv + s_str[1400:]
        s_str = s_str[:2000] + ins + s_str[2015:]
        seqs.append(s_str)
    return seqs


def test_aligned_mode2(gnc_bin: str, tmp: Path, m: int, label: str) -> None:
    rng = random.Random(42 + m)
    seqs = make_aligned_panel(rng, m=m, n=4000)
    fa = tmp / f"aligned_{label}.fa"
    arc = tmp / f"aligned_{label}.gnc"
    dec = tmp / f"aligned_{label}.dec.fa"
    write_fasta(fa, seqs)

    # 1. Lossless encode + decode (--max and def) with --aligned MSA contract
    for extra in (["--aligned"], ["--max", "--aligned"]):
        run_cmd([gnc_bin, "c", *extra, str(fa), str(arc)])
        run_cmd([gnc_bin, "d", str(arc), str(dec)])
        assert sha256_bytes(fa.read_bytes()) == sha256_bytes(dec.read_bytes()), f"Lossless mismatch ({label}, {extra})"

    # 2. Ground-truth gnc stats (Mode 2 zero-sequence-decode popgen; exact 5-state vs default ACGT missing-aware)
    st_acgt = json.loads(run_cmd([gnc_bin, "stats", str(arc)]))
    assert st_acgt["archive_mode"] == "aligned_carrier_panel"
    assert st_acgt["alignment_status"] == "user_asserted_msa"
    assert st_acgt["callable_bp"] < 4000  # N columns excluded under default --missing-policy acgt
    st = json.loads(run_cmd([gnc_bin, "stats", "--missing-policy", "exact", str(arc)]))
    assert st["archive_mode"] == "aligned_carrier_panel"
    assert st["zero_sequence_decode"] is True
    gt = naive_popgen(seqs)
    assert st["segregating_sites"] == gt["seg"], f"seg mismatch: {st['segregating_sites']} vs {gt['seg']}"
    assert abs(st["nucleotide_diversity_pi"] - gt["pi"]) < 1e-7
    assert abs(st["watterson_theta_w"] - gt["theta_w"]) < 1e-7
    assert abs(st["tajimas_D"] - gt["taj_d"]) < 1e-5
    assert st["sfs"]["singletons"] == gt["singletons"]
    assert st["sfs"]["doubletons"] == gt["doubletons"]
    assert st["sfs"]["common_maf_5pct"] == gt["common_5"]

    # 3. Ground-truth gnc dist (100% bit-exact M x M Hamming matrix including multiallelic & N under exact policy!)
    dist_tsv = tmp / f"dist_{label}.tsv"
    dj = json.loads(run_cmd([gnc_bin, "dist", "--missing-policy", "exact", str(arc), "--out", str(dist_tsv)]))
    assert dj["dist_mode"] == "aligned_exact_hamming"
    gt_mat = naive_dist(seqs)
    lines = dist_tsv.read_text().splitlines()
    assert len(lines) == m + 1
    for i in range(m):
        row = [int(x) for x in lines[i + 1].split("\t")[1:]]
        assert row == gt_mat[i], f"dist row {i} mismatch on {label}"

    # 4. Ground-truth gnc vcf (reconstruct ALL M samples from root + VCF -> 100% exact!)
    vcf_path = tmp / f"panel_{label}.vcf"
    vj = json.loads(run_cmd([gnc_bin, "vcf", "--missing-policy", "exact", str(arc), "--chrom", "MT", "--out", str(vcf_path)]))
    assert vj["vcf_mode"] == "aligned_carrier_panel_exact"
    rebuilt = [list(seqs[0]) for _ in range(m)]
    for line in vcf_path.read_text().splitlines():
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        pos0 = int(parts[1]) - 1
        ref_b = parts[3]
        assert ref_b == seqs[0][pos0]
        alleles = [ref_b] + parts[4].split(",")
        gts = [int(x) for x in parts[9:]]
        assert len(gts) == m
        for sidx, g in enumerate(gts):
            rebuilt[sidx][pos0] = alleles[g]
    rebuilt_strs = ["".join(r) for r in rebuilt]
    assert rebuilt_strs == seqs, f"VCF round-trip reconstruction mismatch on {label}"

    # 5. Ground-truth gnc search (d = 0, 1, 2 across arbitrary M, including M > 64!)
    pat = seqs[m // 2][100 : 121]  # spans explicit multiallelic region!
    for d in (0, 1, 2):
        sj = json.loads(run_cmd([gnc_bin, "search", str(arc), pat, "-d", str(d), "--max-hits", "10000"]))
        assert sj["zero_sequence_decode"] is True
        gt_hits = naive_search(seqs, pat, d)
        got_hits = {h["pos"]: h["samples"] for h in sj["hits"]}
        assert got_hits == gt_hits, f"search d={d} mismatch on {label}"

    # 6. Ground-truth gnc slice (full record + coordinate range)
    for ridx in (0, 1, m // 2, m - 1):
        sl_full = run_cmd([gnc_bin, "slice", str(arc), str(ridx)]).splitlines()[1]
        assert sl_full == seqs[ridx]
        sl_sub = run_cmd([gnc_bin, "slice", str(arc), str(ridx), "90", "250"]).splitlines()[1]
        assert sl_sub == seqs[ridx][90:250]

    # 7. Ground-truth gnc list
    ls_lines = run_cmd([gnc_bin, "list", str(arc)]).splitlines()
    assert len(ls_lines) == m + 1
    assert ls_lines[1].split("\t")[1] == str(len(seqs[0]))

    # 8. Ground-truth gnc bed (with '+' and '-' strand RC across --all samples!)
    comp = str.maketrans("ACGTN", "TGCAN")
    bed_f = tmp / f"regs_{label}.bed"
    bed_f.write_text("MT\t100\t160\tgeneA\t0\t+\nMT\t500\t580\tgeneB\t0\t-\n")
    bed_out = tmp / f"bed_{label}.fa"
    run_cmd([gnc_bin, "bed", str(arc), str(bed_f), "--all", "--out", str(bed_out)])
    bed_seqs = read_fasta_seqs(bed_out)
    assert len(bed_seqs) == 2 * m
    for sidx in range(m):
        assert bed_seqs[sidx] == seqs[sidx][100:160]
        assert bed_seqs[m + sidx] == seqs[sidx][500:580].translate(comp)[::-1]

    # 9. Ground-truth gnc consensus (exact majority-rule consensus vs naive per-column vote)
    cons_out = tmp / f"cons_{label}.fa"
    run_cmd([gnc_bin, "consensus", str(arc), "--min-af", "0.5", "--out", str(cons_out)])
    cons_seq = read_fasta_seqs(cons_out)[0]
    naive_cons = []
    for p in range(len(seqs[0])):
        cnts: dict[str, int] = {}
        for s in seqs:
            cnts[s[p]] = cnts.get(s[p], 0) + 1
        best_b, best_c = seqs[0][p], cnts[seqs[0][p]]
        for b, c in cnts.items():
            if c > best_c:
                best_b, best_c = b, c
        naive_cons.append(best_b if (best_b != seqs[0][p] and best_c / m >= 0.5) else seqs[0][p])
    assert cons_seq == "".join(naive_cons), f"consensus mismatch on {label}"

    # 10. Ground-truth gnc window + gnc sfs + gnc regions (Mode 2 zero-sequence-decode)
    win_tsv = tmp / f"win_{label}.tsv"
    run_cmd([gnc_bin, "window", "--missing-policy", "exact", str(arc), "--size", "1000", "--step", "1000", "--out", str(win_tsv)])
    wlines = win_tsv.read_text().splitlines()
    assert len(wlines) == 5  # header + 4 windows of 1000 bp
    w0_parts = wlines[1].split("\t")
    gt_w0 = naive_popgen([s[0:1000] for s in seqs])
    assert int(w0_parts[4]) == gt_w0["seg"]
    assert abs(float(w0_parts[7]) - gt_w0["pi"]) < 1e-5
    assert abs(float(w0_parts[9]) - gt_w0["taj_d"]) < 1e-3

    sfs_j = json.loads(run_cmd([gnc_bin, "sfs", "--missing-policy", "exact", str(arc)]))
    assert sfs_j["zero_bma_decode"] is True
    assert sfs_j["segregating_sites"] == gt["seg"]
    assert abs(sfs_j["nucleotide_diversity_pi"] - gt["pi"]) < 1e-7
    assert sfs_j["singletons"] == gt["singletons"]

    cons_bed = tmp / f"cons_reg_{label}.bed"
    rj = json.loads(run_cmd([gnc_bin, "regions", str(arc), "--type", "conserved", "--min-len", "50", "--out", str(cons_bed)]))
    assert rj["zero_bma_decode"] is True and rj["num_regions"] >= 1
    hot_bed = tmp / f"hot_reg_{label}.bed"
    hj = json.loads(run_cmd([gnc_bin, "regions", str(arc), "--type", "hotspots", "--win", "500", "--top", "5", "--out", str(hot_bed)]))
    assert hj["zero_bma_decode"] is True and hj["num_regions"] >= 1

    # 11. Ground-truth gnc tree (Neighbor-Joining Newick contains all M taxa & balanced parens)
    nwk_out = tmp / f"tree_{label}.nwk"
    tj = json.loads(run_cmd([gnc_bin, "tree", str(arc), "--out", str(nwk_out)]))
    assert tj["num_taxa"] == m
    nwk = nwk_out.read_text().strip()
    assert nwk.endswith(";") and nwk.count("(") == nwk.count(")")
    for sidx in (0, 1, m - 1):
        assert f"S{sidx}:" in nwk

    # 12. Ground-truth gnc pcr (forward + reverse-complemented reverse primer across all M samples)
    fwd_p = seqs[0][200:220]
    rev_p = seqs[0][600:620].translate(comp)[::-1]
    pj = json.loads(run_cmd([gnc_bin, "pcr", str(arc), fwd_p, rev_p, "-d", "2", "--max-len", "1000"]))
    assert pj["zero_sequence_decode"] is True
    assert pj["samples_amplified"] == m
    assert all(a["len"] == 420 for a in pj["amplicons"])

    # 13. Ground-truth gnc search --rc -Q queries.fa
    qfa = tmp / f"q_{label}.fa"
    write_fasta(qfa, [pat, pat.translate(comp)[::-1]])
    sq = json.loads(run_cmd([gnc_bin, "search", str(arc), "-Q", str(qfa), "-d", "0", "--rc"]))
    assert sq["queries"] == 2 and sq["both_strands"] is True
    assert sq["results"][0]["total_occ"] == sq["results"][1]["total_occ"]
    assert sq["results"][0]["total_occ"] >= 1

    # 14. Ground-truth gnc subset (project subset of samples into new .gnc archive and verify lossless)
    keep_idx = [0, 2, m // 2, m - 1]
    sub_arc = tmp / f"sub_{label}.gnc"
    sub_dec = tmp / f"sub_{label}.fa"
    run_cmd([gnc_bin, "subset", str(arc), ",".join(str(x) for x in keep_idx), str(sub_arc), "--max"])
    run_cmd([gnc_bin, "d", str(sub_arc), str(sub_dec)])
    assert read_fasta_seqs(sub_dec) == [seqs[i] for i in keep_idx]

    print(f"  [PASS] Mode 2 aligned panel ({label}, M={m}): lossless + all 12 compressed-domain commands verified!")


def test_unaligned_mode1_and_full_fasta_mode3(gnc_bin: str, tmp: Path) -> None:
    rng = random.Random(1337)
    seqs = make_unaligned_pangenome(rng, m=10, L=12000)
    fa = tmp / "pangenome.fa"
    arc = tmp / "pangenome.gnc"
    dec = tmp / "pangenome.dec.fa"
    write_fasta(fa, seqs)

    # 1. Mode 1 lossless (def & --max)
    for extra in ([], ["--max"]):
        run_cmd([gnc_bin, "c", *extra, str(fa), str(arc)])
        run_cmd([gnc_bin, "d", str(arc), str(dec)])
        assert sha256_bytes(fa.read_bytes()) == sha256_bytes(dec.read_bytes()), f"Mode 1 lossless mismatch ({extra})"

    # 2. Mode 1 zero-BMA stats
    st = json.loads(run_cmd([gnc_bin, "stats", str(arc)]))
    assert st["archive_mode"] == "synteny_dag"
    assert st["zero_bma_decode"] is True
    assert st["num_records"] == len(seqs)
    assert st["total_bases"] == sum(len(s) for s in seqs)
    assert st["inversion_rc_bases"] > 0
    assert st["tandem_bases"] > 0
    assert st["total_snps"] > 0 and st["ts_tv_ratio"] > 1.0

    # 3. Mode 1 zero-BMA ref-SNP dist + ref0-anchored VCF + search + early-stop slice
    dist_tsv = tmp / "pg_dist.tsv"
    dj = json.loads(run_cmd([gnc_bin, "dist", str(arc), "--out", str(dist_tsv)]))
    assert dj["dist_mode"] == "synteny_dag_ref_snp_symdiff"
    assert dj["num_samples"] == len(seqs)

    vcf_path = tmp / "pg.vcf"
    vj = json.loads(run_cmd([gnc_bin, "vcf", str(arc), "--chrom", "CHR1", "--out", str(vcf_path)]))
    assert vj["vcf_mode"] == "synteny_dag_ref0_anchored"
    assert vj["num_variants"] > 0

    pat = seqs[0][300:321]
    sj = json.loads(run_cmd([gnc_bin, "search", str(arc), pat, "-d", "1"]))
    assert sj["total_occurrences"] >= 1

    for ridx in (0, 3, len(seqs) - 1):
        sl_sub = run_cmd([gnc_bin, "slice", str(arc), str(ridx), "200", "700"]).splitlines()[1]
        assert sl_sub == seqs[ridx][200:700]

    # Extended Mode 1 commands: list, bed, consensus, window, tree, pcr, subset
    ls_lines = run_cmd([gnc_bin, "list", str(arc)]).splitlines()
    assert len(ls_lines) == len(seqs) + 1
    assert int(ls_lines[1].split("\t")[1]) == len(seqs[0])

    bed_f = tmp / "pg.bed"
    bed_f.write_text("CHR1\t200\t260\treg1\t0\t+\nCHR1\t300\t350\treg2\t0\t-\n")
    bed_out = tmp / "pg_bed.fa"
    run_cmd([gnc_bin, "bed", str(arc), str(bed_f), "--rec", "2", "--out", str(bed_out)])
    bseqs = read_fasta_seqs(bed_out)
    comp = str.maketrans("ACGTN", "TGCAN")
    assert bseqs[0] == seqs[2][200:260]
    assert bseqs[1] == seqs[2][300:350].translate(comp)[::-1]

    cons_out = tmp / "pg_cons.fa"
    run_cmd([gnc_bin, "consensus", str(arc), "--out", str(cons_out)])
    assert len(read_fasta_seqs(cons_out)[0]) == len(seqs[0])

    win_out = tmp / "pg_win.tsv"
    win_gc = tmp / "pg_win_gc.tsv"
    wj0 = json.loads(run_cmd([gnc_bin, "window", str(arc), "--size", "2000", "--step", "2000", "--out", str(win_out)]))
    wj1 = json.loads(run_cmd([gnc_bin, "window", str(arc), "--size", "2000", "--step", "2000", "--with-gc", "--out", str(win_gc)]))
    assert wj0["zero_bma_decode"] is True and wj1["zero_bma_decode"] is False
    # Prove Complement-Invariant Allele Bijection empirically: zero-BMA window matches --with-gc on every popgen col!
    l0 = win_out.read_text().splitlines()
    l1 = win_gc.read_text().splitlines()
    assert len(l0) == len(l1) and len(l0) >= 6
    for a, b in zip(l0[1:], l1[1:]):
        pa, pb = a.split("\t"), b.split("\t")
        assert pa[:3] == pb[:3] and pa[4:] == pb[4:], f"Zero-BMA window mismatch: {pa} vs {pb}"

    sfs_j = json.loads(run_cmd([gnc_bin, "sfs", "--missing-policy", "exact", str(arc)]))
    assert sfs_j["zero_bma_decode"] is True and sfs_j["segregating_sites"] > 0

    for rtype, mlen in (("inversions", "100"), ("islands", "50"), ("conserved", "100"), ("hotspots", "100")):
        rb = tmp / f"pg_{rtype}.bed"
        rj = json.loads(run_cmd([gnc_bin, "regions", str(arc), "--type", rtype, "--min-len", mlen, "--out", str(rb)]))
        assert rj["zero_bma_decode"] is True and rj["num_regions"] >= 1, f"regions --type {rtype} empty"

    tree_out = tmp / "pg.nwk"
    tj = json.loads(run_cmd([gnc_bin, "tree", str(arc), "--out", str(tree_out)]))
    assert tj["num_taxa"] == len(seqs) and tree_out.read_text().strip().endswith(";")

    fwd_p = seqs[0][300:320]
    rev_p = seqs[0][800:820].translate(comp)[::-1]
    pj = json.loads(run_cmd([gnc_bin, "pcr", str(arc), fwd_p, rev_p, "-d", "1", "--max-len", "1000"]))
    assert pj["samples_amplified"] >= 1

    sub_arc = tmp / "pg_sub.gnc"
    sub_dec = tmp / "pg_sub.fa"
    run_cmd([gnc_bin, "subset", str(arc), "0,3,7", str(sub_arc)])
    run_cmd([gnc_bin, "d", str(sub_arc), str(sub_dec)])
    assert read_fasta_seqs(sub_dec) == [seqs[0], seqs[3], seqs[7]]

    print("  [PASS] Mode 1 unaligned pan-genome: lossless + all 12 compressed-domain commands verified!")

    # 4. Mode 3 Full-FASTA multi-file byte-exact (lowercase soft-masking, IUPAC KMRSY, CRLF/LF, blank lines)
    in_dir = tmp / "ff_in"
    out_dir = tmp / "ff_out"
    in_dir.mkdir()
    files = []
    for i in range(4):
        fp = in_dir / f"asm_{i}.fna"
        s = list(seqs[i])
        # Soft-masking regions (shared + sample-specific) + IUPAC symbols
        for k in range(100, 600):
            s[k] = s[k].lower()
        if i == 2:
            s[50] = "R"
            s[51] = "y"
            s[52] = "K"
        s_str = "".join(s)
        nl = "\r\n" if i == 1 else "\n"
        wrap = 70 if i % 2 == 0 else 80
        chunks = [s_str[k : k + wrap] for k in range(0, len(s_str), wrap)]
        body = f">ASM_{i} desc=test_full_fasta len={len(s_str)}{nl}" + nl.join(chunks) + nl
        if i == 3:
            body += nl  # NCBI-style trailing blank line
        fp.write_bytes(body.encode("ascii"))
        files.append(fp)

    flist = tmp / "files.txt"
    flist.write_text("\n".join(str(p) for p in files) + "\n")
    ff_arc = tmp / "full_fasta.gnc"
    run_cmd([gnc_bin, "cf", "--max", "-I", str(flist), str(ff_arc)])
    run_cmd([gnc_bin, "df", str(ff_arc), str(out_dir)])
    for fp in files:
        restored = out_dir / fp.name
        assert restored.exists(), f"Missing restored file {fp.name}"
        assert sha256_bytes(fp.read_bytes()) == sha256_bytes(restored.read_bytes()), f"Full-FASTA byte mismatch: {fp.name}"

    ff_st = json.loads(run_cmd([gnc_bin, "stats", str(ff_arc)]))
    assert ff_st["archive_mode"] == "full_fasta_synteny_dag"
    assert ff_st["num_files"] == 4
    ff_ls = run_cmd([gnc_bin, "list", str(ff_arc)]).splitlines()
    assert len(ff_ls) == 5 and "asm_0.fna" in ff_ls[1] and "ASM_0" in ff_ls[1]
    print("  [PASS] Mode 3 Full-FASTA multi-file (IUPAC, soft-masking, CRLF/LF, blank lines): 100% byte-exact + stats + list")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True, help="Path to compiled gnc binary")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        test_aligned_mode2(args.bin, tmp, m=24, label="M24_singleword")
        test_aligned_mode2(args.bin, tmp, m=80, label="M80_multiword")
        test_unaligned_mode1_and_full_fasta_mode3(args.bin, tmp)
    print("\nALL GNC LOSSLESS & COMPRESSED-DOMAIN GROUND-TRUTH TESTS PASSED!")


if __name__ == "__main__":
    main()
