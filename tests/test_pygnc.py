#!/usr/bin/env python3
"""Live test suite for libgnc (C ABI) and pygnc Python bindings."""
from __future__ import annotations

import argparse
import gzip
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
import pygnc  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", required=True, help="Path to libgnc shared library")
    args = ap.parse_args()

    assert pygnc.version(lib_path=args.lib) == "gnc 1.0.0"

    rng = random.Random(2026)
    base = list("".join(rng.choice("ACGT") for _ in range(3000)))
    panel = [list(base) for _ in range(12)]
    # 15 fixed variants separating cases (6..11) from controls (0..5) -> Fisher p < 0.003!
    fixed = [100 + 25 * k for k in range(15)]
    for p in fixed:
        alt = "G" if base[p] != "G" else "A"
        for s in range(6, 12):
            panel[s][p] = alt

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        # Test transparent .fa.gz compression via libgnc in-process!
        fa_gz = tmp / "cohort.fa.gz"
        with gzip.open(fa_gz, "wt") as gz:
            for i, s in enumerate(panel):
                gz.write(f">S{i}\n{''.join(s)}\n")

        arc_p = tmp / "cohort.gnc"
        arc = pygnc.compress(fa_gz, arc_p, max_mode=True, aligned=True, lib_path=args.lib)
        assert arc.backend_mode == "libgnc"

        v = arc.verify()
        assert v["valid"] is True and v["num_records"] == 12 and len(v["content_sha256"]) == 64

        assert arc.coverage()["callable_bp"] == 3000
        qc = arc.qc()
        assert qc["N50"] == 3000 and qc["num_records"] == 12

        st = arc.stats()
        assert st["segregating_sites"] == 15

        pg = arc.pangenome()
        assert pg["openness"] == "closed"

        ani = arc.ani()
        assert ani["pairs_ge_95pct"] == 66 and 99.0 < ani["min_ani_pct"] < 100.0

        paf_txt = arc.paf(min_len=100)
        assert len(paf_txt.splitlines()) == 11

        cl = arc.cluster(threshold=2)
        assert cl["num_clusters"] == 2

        meta_tsv = tmp / "meta.tsv"
        meta_tsv.write_text(
            "sample\tphenotype\n"
            + "".join(f"S{i}\t{'case' if i >= 6 else 'ctrl'}\n" for i in range(12))
        )
        fst = arc.fst(meta=meta_tsv, col="phenotype", a="ctrl", b="case")
        assert fst["fixed_differences"] == 15 and abs(fst["hudson_fst"] - 1.0) < 1e-5

        mk = arc.markers(meta=meta_tsv, col="phenotype", val="case", min_sens=1.0, min_spec=1.0)
        assert mk["perfect_markers"] == 15

        gw = arc.gwas(meta=meta_tsv, col="phenotype", case_val="case", ctrl_val="ctrl", alpha=0.05)
        assert gw["hypotheses_tested"] == 30 and gw["significant_fdr"] == 30 and gw["min_p_value"] < 0.005

        ld = arc.ld(max_dist=5000, min_maf=0.1)
        assert ld["sites_filtered"] == 15 and abs(ld["overall_mean_r2"] - 1.0) < 1e-6

        assert arc.slice("S6", 100, 120) == "".join(panel[6][100:120])

        # Test append via libgnc
        add_fa = tmp / "extra.fa"
        add_fa.write_text(f">extra\n{''.join(panel[0])}\n")
        app_p = tmp / "appended.gnc"
        app_res = arc.append(add_fa, app_p)
        assert app_res["prev_records"] == 12 and app_res["added_records"] == 1 and app_res["total_records"] == 13

        # Test Mode-3 cf with transparent .fa.gz files + real sample names + --out - stdout streaming
        gz_dir = tmp / "gz_cohort"
        gz_dir.mkdir()
        flist = tmp / "gz_files.txt"
        fpaths = []
        for idx, name in enumerate(["ISO_CTRL_A", "ISO_CTRL_B", "ISO_CASE_A", "ISO_CASE_B"]):
            fp = gz_dir / f"{name}.fa.gz"
            seq_idx = 0 if idx < 2 else 6
            with gzip.open(fp, "wt") as gz:
                gz.write(f">{name} sample_desc\n{''.join(panel[seq_idx])}\n")
            fpaths.append(str(fp))
        flist.write_text("\n".join(fpaths) + "\n")
        m3_arc = tmp / "gz_cohort.gnc"
        arc._be.run(["cf", "-I", str(flist), str(m3_arc)])
        paf_stdout = arc._be.run(["paf", str(m3_arc), "--min-len", "100", "--out", "-"])
        assert "ISO_CASE_A" in paf_stdout and "ISO_CTRL_A" in paf_stdout
        vcf_stdout = arc._be.run(["vcf", str(m3_arc), "--out", "-"])
        assert "ISO_CTRL_A\tISO_CTRL_B\tISO_CASE_A\tISO_CASE_B" in vcf_stdout
        df_dir = tmp / "df_out"
        arc._be.run(["df", str(m3_arc), str(df_dir)])
        assert (df_dir / "ISO_CASE_A.fa").exists()

        # --- Part 1 Gap Tests: BGZF VCF + SVs + --samples, GFA v1.0, --index + faidx + -t 4 chunked BMA, sketch & compare ---
        def revcomp(s: str) -> str:
            return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

        # 1. Mode 2 GFA v1.0 (zero-decode) & faidx (1-based inclusive)
        gfa_m2 = arc.gfa(with_seq=True)
        assert gfa_m2.startswith("H\tVN:Z:1.0\tGS:Z:aligned_allele_graph\tga:Z:") and "\nS\t" in gfa_m2 and "\nL\t" in gfa_m2 and "\nP\tS11\t" in gfa_m2
        fai_m2 = arc.faidx()
        assert len(fai_m2.splitlines()) == 12 and fai_m2.splitlines()[0].startswith("S0\t3000\t")
        faidx_sub = "".join(arc.faidx(["S6:101-120"]).splitlines()[1:])
        assert faidx_sub == "".join(panel[6][100:120])

        # 2. Unaligned Mode-1 pan-genome with DEL (120 bp), INS (90 bp), INV (300 bp), and >300 KB total literals (-t 4 --max --index!)
        rng2 = random.Random(777)
        ref = "".join(rng2.choice("ACGT") for _ in range(300000))
        ins_seq = "".join(rng2.choice("ACGT") for _ in range(90))
        hap_del = ref[:40000] + ref[40120:]                                           # 120 bp DEL at 40000
        hap_ins = ref[:80000] + ins_seq + ref[80000:]                                 # 90 bp INS at 80000
        hap_inv = ref[:120000] + revcomp(ref[120000:120300]) + ref[120300:]           # 300 bp INV at 120000..120300
        sv_seqs = [ref, hap_del, hap_ins, hap_inv]
        sv_fa = tmp / "sv_pan.fa"
        sv_fa.write_text("".join(f">R{i}\n{s}\n" for i, s in enumerate(sv_seqs)))

        sv_arc_p = tmp / "sv_pan.gnc"
        sv_arc = pygnc.compress(sv_fa, sv_arc_p, max_mode=True, threads=4, index=True, lib_path=args.lib)
        sv_ver = sv_arc.verify()
        assert sv_ver["valid"] is True and sv_ver["crc32_verified"] is True and sv_ver["num_extensions"] == 1

        # Lossless roundtrip of chunked multi-core BMA archive
        dec_fa = tmp / "sv_pan.dec.fa"
        pygnc.decompress(sv_arc_p, dec_fa, lib_path=args.lib)
        dec_seqs = [line.strip() for line in dec_fa.read_text().splitlines() if line and not line.startswith(">")]
        assert dec_seqs == sv_seqs

        # Direct TLV-seek faidx on Mode 1 (--index + chunked BMA!)
        fai_m1 = sv_arc.faidx()
        assert fai_m1.splitlines()[0].startswith("S0\t300000\t") and fai_m1.splitlines()[1].startswith("S1\t299880\t")
        sub_del = "".join(sv_arc.faidx(["S1:39951-40050"]).splitlines()[1:])
        assert sub_del == hap_del[39950:40050]
        sub_inv = "".join(sv_arc.faidx(["S3:120001-120300"]).splitlines()[1:])
        assert sub_inv == hap_inv[120000:120300]

        # BGZF .vcf.gz + --sv + --samples filtering
        vcf_gz = tmp / "sv_out.vcf.gz"
        vmeta = sv_arc.vcf(chrom="chrTest", sv=True, samples=["S0", "S1", "S2", "S3"], out=vcf_gz)
        assert vmeta["bgzf"] is True and vmeta["num_svs"] >= 3 and vmeta["num_samples"] == 4
        raw_bgz = vcf_gz.read_bytes()
        assert raw_bgz[:4] == b"\x1f\x8b\x08\x04" and raw_bgz[12:16] == b"BC\x02\x00"
        assert raw_bgz[-28:] == bytes([
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43,
            2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0
        ])
        with gzip.open(vcf_gz, "rt") as gz:
            vcf_txt = gz.read()
        assert "SVTYPE=DEL" in vcf_txt and "SVTYPE=INS" in vcf_txt and "SVTYPE=INV" in vcf_txt

        # Tier-0 zero-BMA GFA v1.0 & --with-seq GFA v1.0 on Mode 1
        gfa_out = tmp / "sv.gfa"
        gm = sv_arc.gfa(with_seq=False, out=gfa_out)
        assert gm["zero_bma_decode"] is True and gm["gfa_paths"] == 4 and gm["gfa_segments"] >= 4
        gfa_txt = gfa_out.read_text()
        assert "H\tVN:Z:1.0\tGS:Z:aligned_allele_graph\tga:Z:" in gfa_txt and "-\n" in gfa_txt or "-," in gfa_txt or "-\t" in gfa_txt

        # MinHash sketch & cross-archive compare
        sk = sv_arc.sketch(k=21, sketch_size=500)
        assert sk["num_samples"] == 4 and len(sk["sketches"][0]["hashes"]) == 500
        unrel_fa = tmp / "unrel.fa"
        unrel_fa.write_text(">U0\n" + "".join(rng2.choice("ACGT") for _ in range(50000)) + "\n")
        unrel_arc = tmp / "unrel.gnc"
        pygnc.compress(unrel_fa, unrel_arc, lib_path=args.lib)
        cmp_self = pygnc.compare(sv_arc_p, sv_arc_p, k=21, sketch_size=500, lib_path=args.lib)
        assert cmp_self["max_jaccard"] == 1.0 and cmp_self["mean_est_ani_pct"] > 99.0
        cmp_diff = pygnc.compare(sv_arc_p, unrel_arc, k=21, sketch_size=500, lib_path=args.lib)
        assert cmp_diff["max_jaccard"] < 0.05

    print("ALL LIBGNC C ABI & PYGNC PYTHON BINDING TESTS PASSED!")


if __name__ == "__main__":
    main()
