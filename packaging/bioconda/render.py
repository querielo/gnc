"""Stage a submission recipe from the exact published source tarball."""
import argparse
import hashlib
import re
import shutil
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("repository", help="GitHub owner/repository")
parser.add_argument("tarball", type=Path, help="download of the tag archive")
parser.add_argument("output", type=Path)
args = parser.parse_args()
if not re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", args.repository):
    parser.error("expected owner/repository")
home = "https://github.com/" + args.repository
recipe = Path(__file__).parent
text = (recipe / "meta.yaml").read_text()
digest = hashlib.sha256(args.tarball.read_bytes()).hexdigest()
text = text.replace("  path: ../..", "  url: " + home + "/archive/refs/tags/v{{ version }}.tar.gz\n  sha256: " + digest)
text = text.replace("about:", "about:\n  home: " + home)
args.output.mkdir(parents=True, exist_ok=False)
(args.output / "meta.yaml").write_bytes(text.encode())
for name in ("build.sh", "conda_build_config.yaml"):
    shutil.copyfile(recipe / name, args.output / name)
