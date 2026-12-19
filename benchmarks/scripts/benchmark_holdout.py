#!/usr/bin/env python3
"""Fresh comparisons on four studies plus ablations on earlier panels."""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path
from zipfile import ZipFile

from benchmark_independent import SPECIALISTS, independent, writefa
from benchmark_penalty import NATIVE, check_selection, measure, report, sha

FILES = {
    "fish": (10359946, {
        "C_aceratus_mt.fasta": "9f2c6ed284221d37ae26994ffbf8f323d866911d27d74982749cf434cf51bc13",
        "C_esox_mt.fasta": "6f5c2fc784ad8cd113d160f6222266e15d4c11047b306f10ead45d230301201b",
        "C_gunnari_mt.fasta": "afa72a4b1fdea83def1696304d7af013c7eaa21ffd3a3c4f6c5bf784ba63998d",
        "P_georgianus_mt.fasta": "79a4ebbba89f1e5f83a115c9fd79b19e792db9f4ec568e3d1d08337466932555",
        "T_borchgrevinki_mt.fasta": "8f9768aa412e983c2cdd170b885e5da906713c0f8e64bcbb1c2ca4add69a0645",
    }),
    "iguana": (6462086, {
        "Iguanas_ProteinCodingOnly_MAFFT_27May20.fasta":
            "5648f4d89c2e42c5bef4c7bdd6cdf9bb4102a74d851772bd832a3ca5d97fdb5f",
    }),
    "viper": (10866351, {
        "Vipera_n73p60.fas": "33b2281af0259bf6350bf6b0bd437a7f99eb176379423da67780069f977828ea",
    }),
    "grass": (13778480, {
        "plastome_files.zip": "1a7494c66e77674443a1672f22d06c6818ad4e005a2005f64616c7e91b54e024",
    }),
}
GRASS = "reduced_plastome_concat_CDS_trnLtrnF_trimmed.fna-out.fas"
TOOLS = (*NATIVE, *SPECIALISTS)


def fresh(folder, name):
    symbols = bytes(b if b in b"ACGTN" else ord("N") for b in range(256))
    rows, originals = [], {}
    mapped = 0
    for filename, digest in FILES[name][1].items():
        path = folder / filename
        if sha(path) != digest:
            raise ValueError(filename)
        if name == "grass":
            with ZipFile(path) as archive:
                data = archive.read(GRASS)
            filename = GRASS
        else:
            data = path.read_bytes()
        originals[filename] = data
        if not data.startswith(b">"):
            raise ValueError(filename)
        for record in data[1:].split(b"\n>"):
            seq = b"".join(record.splitlines()[1:]).upper()
            if not seq:
                raise ValueError("Empty record")
            mapped += len(seq.translate(None, b"ACGTN"))
            rows.append(seq.translate(symbols).decode("ascii"))
    return rows, mapped, originals


def compare(work, tools, rounds):
    digest = sha(work / "in.fa")
    trials = []
    for i in range(rounds):
        order = tools[3*i:] + tools[:3*i]
        current = [measure(work, t, ["ref.fa", "tail.fa"], digest) for t in order]
        check_selection(current)
        trials.extend(current)
        print(i, [(t["tool"], t["bytes"]) for t in current], flush=True)
    return dict(fasta_sha256=digest, input_bytes=(work / "in.fa").stat().st_size, trials=trials)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prior", action="store_true")
    args = parser.parse_args()
    tools = NATIVE if args.prior else TOOLS
    data = report(__file__, tools)
    if args.prior:
        panels = ((k, rows, info["masked"], {}) for k, rows, info in independent(args.folder) if info)
    else:
        panels = ((k, *fresh(args.folder, k)) for k in FILES)
    for name, rows, mapped, originals in panels:
        print(name, flush=True)
        with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
            work = Path(tmp)
            (work / "files").write_text("in.fa\n")
            writefa(work / "in.fa", rows)
            with (work / "in.fa").open("rb") as src:
                (work / "ref.fa").write_bytes(src.readline() + src.readline())
                (work / "tail.fa").write_bytes(src.read())
            result = compare(work, tools, 3)
            result.update(records=len(rows), bases=sum(map(len, rows)), mapped=mapped, originals={})
            for file, raw in originals.items():
                (work / "in.fa").write_bytes(raw)
                digest = hashlib.sha256(raw).hexdigest()
                result["originals"][file] = dict(input_sha256=digest, trial=measure(work, "gnc", [], digest))
            data["results"][name] = result
            args.output.write_text(json.dumps(data) + "\n")


if __name__ == "__main__":
    main()
