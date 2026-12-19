#!/usr/bin/env python3
"""Check specialist decoding on the three unmodified FASTA downloads."""
import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from benchmark_independent import FILES, METHODS, SPECIALISTS, sha, timed


def check(data, method, width):
    encode, archive, decode, output = METHODS[method]
    if method.startswith("agc"):
        decode = decode.replace("2000000", str(width))
    with tempfile.TemporaryDirectory(dir="/var/tmp") as tmp:
        src = Path(tmp)
        if method.startswith("agc"):
            cut = data.index(b"\n>") + 1
            (src / "ref.fa").write_bytes(data[:cut])
            (src / "tail.fa").write_bytes(data[cut:])
        else:
            (src / "in.fa").write_bytes(data)
        dst = src / "decode"
        dst.mkdir()
        result = dict(method=method, encode=encode, decode=decode)
        try:
            timed(src, encode)
            file = (src / archive).rename(dst / archive)
            result.update(bytes=file.stat().st_size, sha256=sha(file))
            timed(dst, decode, None if output else "out.fa")
        except subprocess.CalledProcessError as error:
            return dict(result, error=error.returncode)
        restored = (dst / (output or "out.fa")).read_bytes()
        result.update(restored=sha(dst / (output or "out.fa")), exact=restored == data,
                      equal_after_lf=restored.replace(b"\r\n", b"\n") == data.replace(b"\r\n", b"\n"))
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    tools = "measure_process agc mbgc ennaf unnaf".split()
    report = dict(driver=sha(__file__), binaries={t: sha(shutil.which(t)) for t in tools}, results={})
    for name in ("manta", "toad-mt", "toad-rad"):
        _, file, digest = FILES[name]
        path = args.inputs / file
        if sha(path) != digest:
            raise ValueError(file)
        data = path.read_bytes()
        width = 2000000 if name == "manta" else 60
        runs = [check(data, m, width) for m in SPECIALISTS]
        report["results"][name + "-original"] = dict(fasta_sha256=digest, trials=runs)
        print(name, [(r["method"], r.get("exact")) for r in runs], flush=True)
    args.output.write_text(json.dumps(report, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
