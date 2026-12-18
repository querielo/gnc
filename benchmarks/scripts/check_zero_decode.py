"""Replay the published sketch oracles with and without structural literals."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

from benchmark_attack import sha, writefa
from cohorts import benchmark_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--bin", required=True, type=Path)
    args = parser.parse_args()
    args.bin = args.bin.resolve()
    expected = json.loads((Path(__file__).resolve().parents[1] / "cohorts.json").read_text())["results"]
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        src, arc = Path(tmp) / "rows.fa", Path(tmp) / "rows.gnc"
        for name, rows, _ in benchmark_inputs(args.inputs):
            record = expected[name]
            writefa(src, rows)
            if sha(src) != record["fasta_sha256"]:
                raise ValueError(f"{name} input changed")
            for direct in (True, False):
                mode = "--aligned" if direct else "--no-panel"
                subprocess.run([args.bin, "c", "-t", "1", "--max", "--index", mode, src, arc],
                               check=True, stdout=subprocess.DEVNULL)
                if direct and sha(arc) != record["storage"]["gnc"]["rows.gnc"][1]:
                    raise ValueError(f"{name} archive changed")
                cmd = [args.bin, "sketch", arc, "-k", "21", "-s", "1000"]
                guard = subprocess.run([*cmd, "--zero-decode"], capture_output=True)
                if direct:
                    guard.check_returncode()
                    output = guard.stdout
                else:
                    if not guard.returncode or b"--zero-decode forbids" not in guard.stderr:
                        raise ValueError(f"{name} guard did not reject a structural scan")
                    output = subprocess.check_output(cmd)
                doc = json.loads(output)
                hashes = "".join(" ".join(map(str, row["hashes"])) + "\n" for row in doc["sketches"])
                if doc["zero_sequence_decode"] != direct or sha256(hashes.encode()).hexdigest() != record["sketch_sha256"]:
                    raise ValueError((name, mode, "unexpected path or sketch"))
            print(name, len(rows), "rows, both paths matched", flush=True)
            seen.add(name)
    if seen != set(expected):
        raise ValueError("Missing cohort")


if __name__ == "__main__":
    main()
