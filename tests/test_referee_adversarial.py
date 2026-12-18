#!/usr/bin/env python3
"""Adversarial regression suite covering all independent referee findings:

1. Critical Issue 1: Mode 2 compensating-indel frameshift detection + --aligned contract gating.
2. Critical Issue 2: Pairwise callable cores, low-coverage ANI/cluster gating (--min-callable-frac),
   and third-record addition invariance.
3. Critical Issue 3: All-N panel & missing-data-aware policies (--missing-policy acgt|exact|iupac)
   with explicit JSON null for undefined estimates (never silent 0.0 or 100% ANI).
4. Major Issue 4: Adaptive Mode-2 sketching (certified_prefix on sparse vs streaming_virtual on
   dense 5% edits) with 100% hash-for-hash oracle equivalence.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import random
import subprocess
import tempfile
from pathlib import Path

BASE_TO_2BIT = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP_2BIT = (3, 2, 1, 0)
MASK64 = (1 << 64) - 1


def splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK64
    return (x ^ (x >> 31)) & MASK64


def naive_canonical_minhash(seqs: list[str], k: int, s: int) -> list[list[int]]:
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    out = []
    for seq in seqs:
        fwd = 0
        rev = 0
        run = 0
        hashes: set[int] = set()
        for ch in seq:
            b = BASE_TO_2BIT.get(ch)
            if b is None:
                fwd = 0
                rev = 0
                run = 0
                continue
            fwd = ((fwd << 2) | b) & mask
            rev = (rev >> 2) | (COMP_2BIT[b] << shift)
            run += 1
            if run >= k:
                hashes.add(splitmix64(fwd if fwd < rev else rev))
        out.append(sorted(hashes)[:s])
    return out


def run_ok(cmd: list[str]) -> str:
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise AssertionError(f"Expected success ({r.returncode}): {' '.join(cmd)}\nSTDERR:\n{r.stderr}\nSTDOUT:\n{r.stdout}")
    return r.stdout


def run_fail(cmd: list[str]) -> str:
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode == 0:
        raise AssertionError(f"Expected non-zero exit for: {' '.join(cmd)}\nSTDOUT:\n{r.stdout}")
    return r.stderr


def write_fa(path: Path, seqs: list[str], prefix: str = "S") -> None:
    with path.open("w", encoding="utf-8") as fh:
        for i, seq in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{seq}\n")


def parse_matrix(path: Path) -> list[list[str]]:
    return [line.split("\t")[1:] for line in path.read_text(encoding="utf-8").splitlines()[1:]]


def test_issue1_compensating_indels_and_aligned_contract(gnc: str, tmp: Path) -> None:
    rng = random.Random(101)
    root = "".join(rng.choice("ACGT") for _ in range(100_000))
    # 1-bp deletion at 20,000 + compensating 1-bp insertion at 25,000 -> equal length 100,000 bp,
    # ~3,750 positional mismatches if blindly treated as an alignment!
    shifted = root[:20_000] + root[20_001:25_000] + "A" + root[25_000:]
    assert len(shifted) == len(root) == 100_000
    seqs = [root] * 24 + [shifted] * 24

    fa = tmp / "comp_indel_48x100k.fa"
    arc = tmp / "comp_indel_48x100k.gnc"
    dec = tmp / "comp_indel_48x100k.dec.fa"
    write_fa(fa, seqs)

    run_ok([gnc, "c", str(fa), str(arc)])
    run_ok([gnc, "d", str(arc), str(dec)])
    dec_seqs: list[str] = []
    cur: list[str] = []
    for line in dec.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur:
                dec_seqs.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        dec_seqs.append("".join(cur))
    assert dec_seqs == seqs, "Lossless sequence mismatch on compensating-indel panel"

    v = json.loads(run_ok([gnc, "verify", str(arc)]))
    assert v["archive_mode"] == "synteny_dag", f"Frameshift panel wrongly routed to {v['archive_mode']}"
    assert v["alignment_status"] == "structural_dag"

    sfs = json.loads(run_ok([gnc, "sfs", str(arc)]))
    assert sfs["segregating_sites"] <= 10, f"Compensating indel inflated SNPs to {sfs['segregating_sites']}"

    dist = json.loads(run_ok([gnc, "dist", str(arc)]))
    assert (dist["max_distance"] or 0) <= 10, f"Compensating indel inflated max_distance to {dist['max_distance']}"

    # Now test unverified Mode-2 equal-length positional panel (no frameshift, no --aligned)
    panel = [list(root[:10_000]) for _ in range(8)]
    for pos in (100, 500, 1500, 3000):
        alt = "C" if panel[0][pos] != "C" else "G"
        for s in range(4, 8):
            panel[s][pos] = alt
    fa_unv = tmp / "unverified_m2.fa"
    arc_unv = tmp / "unverified_m2.gnc"
    arc_aln = tmp / "aligned_m2.gnc"
    write_fa(fa_unv, ["".join(s) for s in panel])

    run_ok([gnc, "c", str(fa_unv), str(arc_unv)])
    vu = json.loads(run_ok([gnc, "verify", str(arc_unv)]))
    assert vu["archive_mode"] == "aligned_carrier_panel"
    assert vu["alignment_status"] == "positional_unverified"

    # Alignment-dependent commands must refuse unverified Mode 2 by default
    for cmd in (
        ["dist", str(arc_unv)],
        ["ani", str(arc_unv)],
        ["cluster", str(arc_unv), "--threshold", "2"],
        ["tree", str(arc_unv)],
        ["vcf", str(arc_unv)],
        ["sfs", str(arc_unv)],
        ["fst", str(arc_unv), "--pop1", "0,1,2,3", "--pop2", "4,5,6,7"],
        ["ld", str(arc_unv)],
        ["window", str(arc_unv), "--size", "1000", "--step", "1000"],
        ["markers", str(arc_unv), "--group", "4,5,6,7"],
        ["gwas", str(arc_unv), "--cases", "4,5,6,7", "--controls", "0,1,2,3"],
        ["consensus", str(arc_unv)],
    ):
        err = run_fail([gnc, *cmd])
        assert "--aligned" in err and "--allow-unverified-alignment" in err, f"Unexpected error for {cmd}: {err}"

    # Explicit opt-in --allow-unverified-alignment succeeds
    sfs_u = json.loads(run_ok([gnc, "sfs", "--allow-unverified-alignment", str(arc_unv)]))
    assert sfs_u["segregating_sites"] == 4

    # Re-encoding with --aligned marks archive as user_asserted_msa and enables all commands cleanly
    run_ok([gnc, "c", "--aligned", str(fa_unv), str(arc_aln)])
    va = json.loads(run_ok([gnc, "verify", str(arc_aln)]))
    assert va["alignment_status"] == "user_asserted_msa"
    assert json.loads(run_ok([gnc, "sfs", str(arc_aln)]))["segregating_sites"] == 4
    print("  [PASS] Issue 1: Compensating-indel frameshift detection + --aligned contract gating")


def test_issue2_low_coverage_and_pairwise_invariance(gnc: str, tmp: Path) -> None:
    rng = random.Random(202)
    # 2A: Two 100 kb sequences sharing only a 102 bp initial segment (0.102% coverage)
    shared = "".join(rng.choice("ACGT") for _ in range(102))
    s0 = shared + "".join(rng.choice("ACGT") for _ in range(100_000 - 102))
    s1 = shared + "".join(rng.choice("ACGT") for _ in range(100_000 - 102))
    fa_low = tmp / "low_cov_102bp.fa"
    arc_low = tmp / "low_cov_102bp.gnc"
    write_fa(fa_low, [s0, s1])
    run_ok([gnc, "c", str(fa_low), str(arc_low)])

    ani_tsv = tmp / "low_cov_ani.tsv"
    aj = json.loads(run_ok([gnc, "ani", str(arc_low), "--out", str(ani_tsv)]))
    assert aj["mean_ani_pct"] is None, f"Expected null mean ANI at 0.102% coverage, got {aj['mean_ani_pct']}"
    assert aj["pairs_ge_95pct"] == 0, f"Expected 0 pairs >=95% ANI, got {aj['pairs_ge_95pct']}"
    mat = parse_matrix(ani_tsv)
    assert mat[0][1] == "NA" and mat[1][0] == "NA", f"Expected NA off-diagonal at 0.102% coverage, got {mat}"

    cl = json.loads(run_ok([gnc, "cluster", str(arc_low), "--threshold", "5"]))
    assert cl["num_clusters"] == 2, f"Low-coverage pair must not merge into 1 cluster, got {cl['num_clusters']}"

    # Relaxing --min-callable-frac to 0.001 exposes exact 100.0% identity on the 102 shared bases
    aj_rel = json.loads(run_ok([gnc, "ani", "--min-callable-frac", "0.001", str(arc_low)]))
    assert aj_rel["mean_ani_pct"] is not None and abs(aj_rel["mean_ani_pct"] - 100.0) < 1e-4

    # 2B: Third-record addition invariance — adding an unrelated 3rd record must NOT destroy ANI(0, 1)
    r0 = "".join(rng.choice("ACGT") for _ in range(12_000))
    r1_list = list(r0)
    # Introduce 500 evenly spaced substitutions (~4.17% divergence -> ~95.83% ANI, leaving 23-bp seed runs)
    for pos in range(12, 12_000, 24):
        r1_list[pos] = "C" if r1_list[pos] != "C" else "G"
    r1 = "".join(r1_list) + "ACGTACGT"  # unequal length -> Mode 1
    r2 = "".join(rng.choice("ACGT") for _ in range(11_500))  # unrelated 3rd sequence

    fa2 = tmp / "pair_2rec.fa"
    fa3 = tmp / "pair_3rec.fa"
    arc2 = tmp / "pair_2rec.gnc"
    arc3 = tmp / "pair_3rec.gnc"
    write_fa(fa2, [r0, r1])
    write_fa(fa3, [r0, r1, r2])
    run_ok([gnc, "c", str(fa2), str(arc2)])
    run_ok([gnc, "c", str(fa3), str(arc3)])

    ani2_tsv = tmp / "ani2.tsv"
    ani3_tsv = tmp / "ani3.tsv"
    json.loads(run_ok([gnc, "ani", str(arc2), "--out", str(ani2_tsv)]))
    json.loads(run_ok([gnc, "ani", str(arc3), "--out", str(ani3_tsv)]))
    m2 = parse_matrix(ani2_tsv)
    m3 = parse_matrix(ani3_tsv)
    assert m2[0][1] != "NA" and m3[0][1] == m2[0][1], f"Pairwise ANI(0,1) changed on 3rd record: {m2[0][1]} vs {m3[0][1]}"
    assert m3[0][2] == "NA" and m3[1][2] == "NA", f"Unrelated 3rd record should be NA: {m3}"
    print("  [PASS] Issue 2: Low-coverage gating (0.102% -> NA, 2 clusters) + 3rd-record pairwise ANI invariance")


def test_issue3_all_n_and_missing_policies(gnc: str, tmp: Path) -> None:
    # 3A: 48 x 100 kb all-N aligned panel
    all_n = ["N" * 100_000 for _ in range(48)]
    fa_n = tmp / "all_n_48x100k.fa"
    arc_n = tmp / "all_n_48x100k.gnc"
    write_fa(fa_n, all_n)
    run_ok([gnc, "c", "--aligned", str(fa_n), str(arc_n)])

    cov = json.loads(run_ok([gnc, "coverage", str(arc_n)]))
    assert cov["callable_bp"] == 0, f"All-N panel must have 0 callable_bp under acgt, got {cov['callable_bp']}"

    st = json.loads(run_ok([gnc, "stats", str(arc_n)]))
    assert st["callable_bp"] == 0
    assert st["nucleotide_diversity_pi"] is None
    assert st["watterson_theta_w"] is None
    assert st["tajimas_D"] is None

    ani = json.loads(run_ok([gnc, "ani", str(arc_n)]))
    assert ani["mean_ani_pct"] is None and ani["pairs_ge_95pct"] == 0

    sfs = json.loads(run_ok([gnc, "sfs", str(arc_n)]))
    assert sfs["callable_bp"] == 0 and sfs["nucleotide_diversity_pi"] is None

    fst = json.loads(run_ok([gnc, "fst", str(arc_n), "--pop1", "0,1,2,3", "--pop2", "4,5,6,7"]))
    assert fst["callable_bp"] == 0 and fst["hudson_fst"] is None

    ld = json.loads(run_ok([gnc, "ld", str(arc_n)]))
    assert ld["callable_bp"] == 0 and ld["overall_mean_r2"] is None

    # Exact 5-state symbol mode explicitly opts into comparing N == N
    cov_ex = json.loads(run_ok([gnc, "coverage", "--missing-policy", "exact", str(arc_n)]))
    assert cov_ex["callable_bp"] == 100_000
    ani_ex = json.loads(run_ok([gnc, "ani", "--missing-policy", "exact", str(arc_n)]))
    assert ani_ex["mean_ani_pct"] == 100.0

    # 3B: Mode 1 unequal-length panel with 1,000 N's in Ref-0 -> excluded by Tier-0 zero-BMA under acgt
    rng = random.Random(303)
    m1_r0 = "".join(rng.choice("ACGT") for _ in range(4000)) + ("N" * 1000) + "".join(rng.choice("ACGT") for _ in range(4000))
    m1_r1 = m1_r0 + "ACGTACGTACGT"
    fa_m1n = tmp / "mode1_n.fa"
    arc_m1n = tmp / "mode1_n.gnc"
    write_fa(fa_m1n, [m1_r0, m1_r1])
    run_ok([gnc, "c", str(fa_m1n), str(arc_m1n)])
    cov_m1_acgt = json.loads(run_ok([gnc, "coverage", str(arc_m1n)]))
    cov_m1_exact = json.loads(run_ok([gnc, "coverage", "--missing-policy", "exact", str(arc_m1n)]))
    assert cov_m1_acgt["callable_bp"] == 8000, f"Mode 1 Tier-0 N-mask expected 8000, got {cov_m1_acgt['callable_bp']}"
    assert cov_m1_exact["callable_bp"] == 9000, f"Mode 1 exact expected 9000, got {cov_m1_exact['callable_bp']}"
    print("  [PASS] Issue 3: All-N 48x100k panel (0 callable, null stats) + acgt/exact policies (Mode 1 & Mode 2)")


def test_issue4_adaptive_sketching(gnc: str, tmp: Path) -> None:
    rng = random.Random(404)
    L = 20_000
    M = 24
    root = list("".join(rng.choice("ACGT") for _ in range(L)))

    for label, rate, expected_strat in (
        ("sparse_0.01pct", 0.0001, "certified_prefix"),
        ("dense_5pct", 0.05, "streaming_virtual"),
    ):
        panel = ["".join(root)]
        n_mut = max(1, int(L * rate))
        for _ in range(1, M):
            seq = list(root)
            for pos in rng.sample(range(L), n_mut):
                seq[pos] = rng.choice([b for b in "ACGT" if b != seq[pos]])
            panel.append("".join(seq))

        fa = tmp / f"sketch_{label}.fa"
        arc = tmp / f"sketch_{label}.gnc"
        sk_out = tmp / f"sketch_{label}.json"
        write_fa(fa, panel)
        run_ok([gnc, "c", "--aligned", str(fa), str(arc)])

        meta = json.loads(run_ok([gnc, "sketch", str(arc), "-k", "21", "-s", "500", "--out", str(sk_out)]))
        assert meta["sketch_strategy"] == expected_strat, (
            f"Expected {expected_strat} on {label}, got {meta['sketch_strategy']}"
        )
        got = json.loads(sk_out.read_text(encoding="utf-8"))
        oracle = naive_canonical_minhash(panel, k=21, s=500)
        assert len(got["sketches"]) == M
        for i in range(M):
            got_h = [int(x, 16) if isinstance(x, str) else int(x) for x in got["sketches"][i]["hashes"]]
            assert got_h == oracle[i], f"Sketch hash mismatch on {label} sample {i}"
    print("  [PASS] Issue 4: Adaptive sketching (certified_prefix on 0.01%, streaming_virtual on 5%, 100% oracle-exact)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    args = ap.parse_args()
    gnc = str(Path(args.bin).resolve())
    with tempfile.TemporaryDirectory(prefix="gnc_referee_adv_") as td:
        tmp = Path(td)
        test_issue1_compensating_indels_and_aligned_contract(gnc, tmp)
        test_issue2_low_coverage_and_pairwise_invariance(gnc, tmp)
        test_issue3_all_n_and_missing_policies(gnc, tmp)
        test_issue4_adaptive_sketching(gnc, tmp)
    print("ALL 4 REFEREE ADVERSARIAL SUITES PASSED!")


if __name__ == "__main__":
    main()
