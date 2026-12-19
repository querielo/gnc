"""Exercise the CLI from a clean extraction of a release asset."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


asset = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    shutil.unpack_archive(asset, root)
    executable = "gnc.exe" if os.name == "nt" else "gnc"
    gnc, = root.glob(f"*/bin/{executable}")
    sample = b">one example\r\nacgtTAGCGTACGA\r\n>two\r\nACGTTAGAGTACNN\r\n"
    (root / "demo.fa").write_bytes(sample)

    def run(*args):
        return subprocess.check_output([gnc, *args], cwd=root)

    run("--version")
    run("pack", "--index", "demo.fa", "demo.gnc")
    run("verify", "demo.gnc")
    interval = run("faidx", "--zero-decode", "demo.gnc", "one:2-7")
    assert b"".join(interval.splitlines()[1:]) == b"CGTTAG"
    sketch = json.loads(run("sketch", "--zero-decode", "demo.gnc", "-k", "5", "-s", "4"))
    assert sketch["zero_sequence_decode"] and len(sketch["sketches"]) == 2
    run("unpack", "demo.gnc", "restored")
    assert (root / "restored" / "demo.fa").read_bytes() == sample
    print(f"{asset.name}: direct interval, direct sketch and byte-exact recovery passed")
