"""Optional cross-reader checks for files produced by the GNC CLI."""
import argparse
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", required=True, type=Path)
    exe = parser.parse_args().bin.resolve()
    import gfapy
    import pysam
    from Bio import Phylo, SeqIO

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(*args):
            return subprocess.check_output([exe, *args], cwd=root)

        def export(command, filename, *options):
            run(command, "panel.gnc", "--zero-decode", *options, "--out", filename)
            return root / filename

        rows = {f"S{i}": "ACGT" * 100 + ("A" if i else "T") for i in range(10)}
        source = root / "input.fa"
        source.write_text("".join(f">{name}\n{row}\n" for name, row in rows.items()))
        run("c", "--aligned", source, "panel.gnc")

        index_path = root / "panel.2bit"
        run("twobit", "panel.gnc", index_path, "--zero-decode")
        assert {rec.id: str(rec.seq) for rec in SeqIO.parse(index_path, "twobit")} == rows

        fasta = export("faidx", "rows.fa", "--all")
        export("faidx", "rows.fa.fai")
        assert {rec.id: str(rec.seq) for rec in SeqIO.parse(fasta, "fasta")} == rows
        with pysam.FastaFile(str(fasta)) as index:
            for name, row in rows.items():
                assert index.fetch(name, 55, 125) == row[55:125]

        tree = Phylo.read(export("tree", "rows.nwk"), "newick")
        assert sorted(leaf.name for leaf in tree.get_terminals()) == sorted(rows)
        graph = gfapy.Gfa.from_file(str(export("gfa", "rows.gfa", "--with-seq")), vlevel=3)
        assert sorted(graph.path_names) == sorted(rows)

        vcf = export("vcf", "rows.vcf.gz", "--bgzf")
        pysam.tabix_index(str(vcf), preset="vcf")
        with pysam.VariantFile(str(vcf)) as variants:
            site, = variants.fetch("REF0", 400, 401)
            assert site.pos == 401 and site.alleles == ("T", "A")
            for name, row in rows.items():
                assert site.samples[name]["GT"] == (int(row[-1] == "A"),)

    print("FASTA, twoBit, FAI, Newick, GFA and indexed VCF passed independent reader checks.")


if __name__ == "__main__":
    main()
