"""Validate public v1 report fields with python -m pip install jsonschema."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from jsonschema import Draft202012Validator

schemas = Path(__file__).resolve().parents[1] / "schemas/v1"
exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as work:
    def run(*cmd):
        return subprocess.check_output([exe, *cmd], cwd=work)

    source = Path(work) / "sample.fa"
    source.write_text("".join(f">S{i}\n{'ACGT' * 100}{'A' if i else 'T'}\n" for i in range(10)))
    for options in [("pack",), ("c", "--aligned")]:
        run(*options, source, "a.gnc")
        for path in schemas.glob("*.json"):
            schema = json.loads(path.read_text())
            Draft202012Validator.check_schema(schema)
            args = ["a.gnc"] * (2 if path.stem == "compare" else 1)
            Draft202012Validator(schema).validate(json.loads(run(path.stem, *args)))
        assert run("sizes", "a.gnc").splitlines()[0] == b"S0\t401"
        assert run("composition", "a.gnc").splitlines()[0] == b"name\tlength\tA\tC\tG\tT\tN\tother\tGC_fraction"
