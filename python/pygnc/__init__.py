"""pygnc: Python interface to GNC (Lossless Pan-Genome Archives for Zero-Decode Analytics).

Automatically uses in-process `libgnc` via ctypes (zero subprocess overhead) when
available, or transparently falls back to the `gnc` executable on PATH.
"""
from __future__ import annotations

import ctypes
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Iterable, Sequence

__version__ = "1.0.0"


class GncError(RuntimeError):
    """Raised when a GNC command returns a non-zero exit code."""


class Reader:
    """Persistent direct reader. Use one context per worker and exact record IDs."""

    def __init__(self, path: str | Path, *, lib_path: str | Path | None = None):
        lib = _Backend(lib_path=lib_path)._lib
        if not lib or not hasattr(lib, "gnc_reader_open"):
            raise GncError("Reader requires libgnc with reader support")
        ptr, text, size = ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t
        lib.gnc_reader_open.argtypes = [text]
        lib.gnc_reader_open.restype = ptr
        lib.gnc_reader_close.argtypes = [ptr]
        lib.gnc_reader_close.restype = lib.gnc_free_string.restype = None
        lib.gnc_reader_fetch.argtypes = [ptr, text, size, size]
        lib.gnc_reader_fetch.restype = ptr
        self._lib = lib
        raw = os.fsencode(path)
        if b"\0" in raw:
            raise ValueError("embedded NUL in path")
        self._handle = lib.gnc_reader_open(raw)
        if not self._handle:
            raise GncError(f"cannot open direct archive {path}")

    def fetch(self, name: str, start: int, end: int) -> str:
        """Return normalized bases in [start, end). Bounds must be in range."""
        if not self._handle:
            raise GncError("reader closed")
        if "\0" in name or not 0 <= start <= end <= ctypes.c_size_t(-1).value:
            raise ValueError("invalid name or interval")
        result = self._lib.gnc_reader_fetch(self._handle, name.encode(), start, end)
        if not result:
            raise GncError(f"cannot fetch {name}[{start}:{end}]")
        try:
            return ctypes.string_at(result, end - start).decode("ascii")
        finally:
            self._lib.gnc_free_string(result)

    def close(self):
        if getattr(self, "_handle", None):
            self._lib.gnc_reader_close(self._handle)
            self._handle = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __reduce__(self):
        raise TypeError("open a separate reader instead of copying a native handle")

    __del__ = close


class _Backend:
    def __init__(self, lib_path: str | Path | None = None, bin_path: str | Path | None = None) -> None:
        self._lib = None
        self._bin: str | None = None
        if lib_path and bin_path:
            raise ValueError("choose a library or executable, not both")
        if bin_path:
            self._bin = str(bin_path)
            return
        candidates: list[Path] = []
        if lib_path:
            if not Path(lib_path).is_file():
                raise FileNotFoundError(lib_path)
            candidates.append(Path(lib_path).resolve())
        env_lib = os.environ.get("GNC_LIB_PATH")
        if env_lib:
            candidates.append(Path(env_lib))
        here = Path(__file__).resolve().parent
        for name in ("libgnc.so", "libgnc.dylib", "gnc.dll", "libgnc.dll"):
            candidates.extend([
                here / name,
                here.parent.parent / "build" / "Release" / name,
                here.parent.parent / "build" / name,
                here.parent.parent / name,
            ])
        for cand in candidates:
            if cand.is_file():
                if os.name == "nt" and hasattr(os, "add_dll_directory"):
                    os.add_dll_directory(str(cand.parent))
                lib = ctypes.CDLL(str(cand))
                lib.gnc_version.restype = ctypes.c_char_p
                lib.gnc_free_string.argtypes = [ctypes.c_void_p]
                lib.gnc_run_cli_capture.argtypes = [
                    ctypes.c_int,
                    ctypes.POINTER(ctypes.c_char_p),
                    ctypes.POINTER(ctypes.c_void_p),
                    ctypes.POINTER(ctypes.c_void_p),
                ]
                lib.gnc_run_cli_capture.restype = ctypes.c_int
                self._lib = lib
                return
        self._bin = str(bin_path or os.environ.get("GNC_BIN_PATH") or shutil.which("gnc") or "gnc")

    @property
    def mode(self) -> str:
        return "libgnc" if self._lib is not None else "cli"

    def run(self, args: Sequence[str]) -> str:
        if any("\0" in a for a in args):
            raise ValueError("embedded NUL in argument")
        if self._lib is not None:
            full = ["gnc", *args]
            c_argv = (ctypes.c_char_p * len(full))(*(a.encode("utf-8") for a in full))
            out_p = ctypes.c_void_p()
            err_p = ctypes.c_void_p()
            rc = self._lib.gnc_run_cli_capture(len(full), c_argv, ctypes.byref(out_p), ctypes.byref(err_p))
            try:
                out_s = ctypes.string_at(out_p).decode("utf-8", errors="replace") if out_p.value else ""
                err_s = ctypes.string_at(err_p).decode("utf-8", errors="replace") if err_p.value else ""
            finally:
                if out_p.value:
                    self._lib.gnc_free_string(out_p)
                if err_p.value:
                    self._lib.gnc_free_string(err_p)
            if rc != 0:
                raise GncError(err_s.strip() or f"GNC failed with code {rc}")
            return out_s
        r = subprocess.run([self._bin or "gnc", *args], capture_output=True, text=True)
        if r.returncode != 0:
            raise GncError(r.stderr.strip() or f"GNC failed with code {r.returncode}")
        return r.stdout


def _csv(items: str | Iterable[int | str]) -> str:
    if isinstance(items, str):
        return items
    return ",".join(str(x) for x in items)


class Archive:
    """Handle to a compressed `.gnc` pan-genome archive for zero-decode analytics."""

    def __init__(self, path: str | Path, backend: _Backend | None = None, *, zero_decode: bool = False) -> None:
        self.path = str(path)
        self._be = backend or _Backend()
        self.zero_decode = zero_decode

    def _run(self, args: list[str]) -> str:
        return self._be.run([*args, "--zero-decode"] if self.zero_decode else args)

    def sizes(self) -> dict[str, int]:
        rows = self._run(["sizes", self.path]).splitlines()
        return {name: int(n) for name, n in (line.split("\t") for line in rows)}

    def composition(self) -> str:
        return self._run(["composition", self.path])

    def gaps(self) -> str:
        return self._run(["gaps", self.path])

    def bed(self, path: str | Path, out: str | Path | None = None) -> str:
        """Extract named intervals using BED column one and optional strand."""
        args = ["bed", self.path, str(path), "--by-name"]
        if out:
            args.extend(["--out", str(out)])
        return self._run(args)

    def export_fasta(self, out: str | Path) -> None:
        """Write normalized records with their archive identifiers."""
        self._run(["faidx", self.path, "--all", "--out", str(out)])

    def unpack(self, directory: str | Path) -> None:
        """Restore original files from a native archive."""
        self._run(["unpack", self.path, str(directory)])

    @property
    def backend_mode(self) -> str:
        return self._be.mode

    def verify(self) -> dict[str, Any]:
        return json.loads(self._run(["verify", self.path]))

    def list(self) -> list[dict[str, Any]]:
        lines = self._run(["list", self.path]).splitlines()
        out = []
        for row in lines[1:]:
            rid, rlen, fname, hdr = row.split("\t", 3)
            out.append({"rec_idx": int(rid), "length": int(rlen), "file": fname, "header": hdr})
        return out

    def qc(self, out: str | Path | None = None) -> dict[str, Any]:
        args = ["qc", self.path]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def stats(self) -> dict[str, Any]:
        return json.loads(self._run(["stats", self.path]))

    def coverage(self, out: str | Path | None = None, *, provenance: str | Path | None = None) -> dict[str, Any]:
        """Common unique root ancestry (Modes 1/3) or aligned columns (Mode 2)."""
        args = ["coverage", self.path]
        if out:
            args += ["--out", str(out)]
        if provenance:
            args += ["--provenance", str(provenance)]
        return json.loads(self._run(args))

    def pangenome(self, out: str | Path | None = None) -> dict[str, Any]:
        args = ["pangenome", self.path]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def sfs(self) -> dict[str, Any]:
        return json.loads(self._run(["sfs", self.path]))

    def window(self, size: int = 1000, step: int | None = None, with_gc: bool = False, out: str | Path | None = None) -> str | dict[str, Any]:
        args = ["window", self.path, "--size", str(size), "--step", str(step or size)]
        if with_gc:
            args.append("--with-gc")
        if out:
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args)

    def regions(self, rtype: str = "conserved", min_len: int = 500, out: str | Path | None = None) -> str | dict[str, Any]:
        args = ["regions", self.path, "--type", rtype, "--min-len", str(min_len)]
        if out:
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args)

    def paf(self, min_len: int = 100, out: str | Path | None = None) -> str | dict[str, Any]:
        args = ["paf", self.path, "--min-len", str(min_len)]
        if out:
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args)

    def dist(self, out: str | Path | None = None) -> dict[str, Any]:
        args = ["dist", self.path]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def ani(self, out: str | Path | None = None) -> dict[str, Any]:
        args = ["ani", self.path]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def tree(self, out: str | Path | None = None) -> str | dict[str, Any]:
        args = ["tree", self.path]
        if out:
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args).strip()

    def cluster(self, threshold: int = 10, out: str | Path | None = None) -> dict[str, Any]:
        args = ["cluster", self.path, "--threshold", str(threshold)]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def fst(
        self,
        pop1: str | Iterable[int | str] | None = None,
        pop2: str | Iterable[int | str] | None = None,
        *,
        meta: str | Path | None = None,
        col: str | None = None,
        a: str | None = None,
        b: str | None = None,
        win: int = 10000,
        out: str | Path | None = None,
        selected_core: bool = False,
    ) -> dict[str, Any]:
        args = ["fst", self.path, "--win", str(win)]
        if meta:
            args += ["--meta", str(meta), "--col", str(col), "--a", str(a), "--b", str(b)]
        else:
            args += ["--pop1", _csv(pop1 or ""), "--pop2", _csv(pop2 or "")]
        if selected_core:
            args.append("--selected-core")
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def ld(self, max_dist: int = 50000, min_maf: float = 0.05, out: str | Path | None = None, *, collapse_alternates: bool = False) -> dict[str, Any]:
        args = ["ld", self.path, "--max-dist", str(max_dist), "--min-maf", str(min_maf)]
        if collapse_alternates:
            args.append("--collapse-alternates")
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def markers(
        self,
        group: str | Iterable[int | str] | None = None,
        *,
        meta: str | Path | None = None,
        col: str | None = None,
        val: str | None = None,
        min_sens: float = 0.9,
        min_spec: float = 0.9,
        out: str | Path | None = None,
    ) -> dict[str, Any]:
        args = ["markers", self.path, "--min-sens", str(min_sens), "--min-spec", str(min_spec)]
        if meta:
            args += ["--meta", str(meta), "--col", str(col), "--val", str(val)]
        else:
            args += ["--group", _csv(group or "")]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def gwas(
        self,
        cases: str | Iterable[int | str] | None = None,
        controls: str | Iterable[int | str] | None = None,
        *,
        meta: str | Path | None = None,
        col: str | None = None,
        case_val: str | None = None,
        ctrl_val: str | None = None,
        alpha: float = 0.05,
        out: str | Path | None = None,
        selected_core: bool = False,
        nonref_only: bool = False,
    ) -> dict[str, Any]:
        args = ["gwas", self.path, "--alpha", str(alpha)]
        if meta:
            args += ["--meta", str(meta), "--col", str(col), "--case-val", str(case_val)]
            if ctrl_val:
                args += ["--ctrl-val", str(ctrl_val)]
        else:
            args += ["--cases", _csv(cases or ""), "--controls", _csv(controls or "")]
        if selected_core:
            args.append("--selected-core")
        if nonref_only:
            args.append("--nonref-only")
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def gfa(self, with_seq: bool = False, out: str | Path | None = None) -> dict[str, Any] | str:
        args = ["gfa", self.path]
        if with_seq:
            args.append("--with-seq")
        if out:
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args)

    def vcf(
        self,
        chrom: str = "REF0",
        *,
        sv: bool = False,
        samples: str | Iterable[int | str] | None = None,
        bgzf: bool = False,
        out: str | Path | None = None,
    ) -> dict[str, Any] | str | bytes:
        """Return VCF text, BGZF bytes, or metadata when writing to a file."""
        args = ["vcf", self.path, "--chrom", chrom]
        if sv:
            args.append("--sv")
        if samples is not None:
            args += ["--samples", _csv(samples)]
        if bgzf:
            args.append("--bgzf")
            if not out or str(out) == "-":
                # Both backends capture stdout as text. Keep binary output out of that channel.
                with tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp) / "variants.vcf.gz"
                    self._run([*args, "--out", str(path)])
                    return path.read_bytes()
        if out and str(out) != "-":
            args += ["--out", str(out)]
            return json.loads(self._run(args))
        return self._run(args)

    def faidx(self, regions: Sequence[str] | None = None, out: str | Path | None = None) -> str:
        args = ["faidx", self.path]
        if regions:
            args.extend([regions] if isinstance(regions, str) else regions)
        if out:
            args += ["--out", str(out)]
        return self._run(args)

    def sketch(self, k: int = 21, sketch_size: int = 1000, out: str | Path | None = None) -> dict[str, Any]:
        args = ["sketch", self.path, "-k", str(k), "-s", str(sketch_size)]
        if out:
            args += ["--out", str(out)]
        return json.loads(self._run(args))

    def search(self, pattern: str, d: int = 0, rc: bool = False, *, policy: str = "literal") -> dict[str, Any]:
        args = ["search", self.path, pattern, "-d", str(d), "--search-policy", policy]
        if rc:
            args.append("--rc")
        return json.loads(self._run(args))

    def slice(self, rec: int | str, start: int | None = None, end: int | None = None) -> str:
        args = ["slice", self.path, str(rec)]
        if (start is None) != (end is None):
            raise ValueError("slice requires both start and end")
        if start is not None and end is not None:
            args += [str(start), str(end)]
        lines = self._run(args).splitlines()
        return lines[1] if len(lines) >= 2 else ""

    def subset(self, recs: str | Iterable[int | str], out: str | Path, max_mode: bool = False) -> dict[str, Any]:
        args = ["subset", self.path, _csv(recs), str(out)]
        if max_mode:
            args.append("--max")
        return json.loads(self._run(args))

    def append(self, new_fasta: str | Path, out: str | Path, max_mode: bool = False, *, aligned: bool = False) -> dict[str, Any]:
        args = ["append", self.path, str(new_fasta), str(out)]
        if max_mode:
            args.append("--max")
        if aligned:
            args.append("--aligned")
        return json.loads(self._run(args))


def open(path: str | Path, lib_path: str | Path | None = None, bin_path: str | Path | None = None,
         *, zero_decode: bool = False) -> Archive:
    return Archive(path, _Backend(lib_path=lib_path, bin_path=bin_path), zero_decode=zero_decode)


def pack(inputs: str | Path | Sequence[str | Path], out: str | Path, *,
         index: bool = False, lib_path: str | Path | None = None, bin_path: str | Path | None = None) -> Archive:
    files = [inputs] if isinstance(inputs, (str, Path)) else list(inputs)
    backend = _Backend(lib_path=lib_path, bin_path=bin_path)
    backend.run(["pack", *(["--index"] if index else []), *(str(path) for path in files), str(out)])
    return Archive(out, backend)


def version(lib_path: str | Path | None = None, bin_path: str | Path | None = None) -> str:
    return _Backend(lib_path=lib_path, bin_path=bin_path).run(["--version"]).strip()


def compress(
    fasta_in: str | Path,
    gnc_out: str | Path,
    max_mode: bool = False,
    threads: int = 1,
    index: bool = False,
    aligned: bool = False,
    lib_path: str | Path | None = None,
    bin_path: str | Path | None = None,
) -> Archive:
    be = _Backend(lib_path=lib_path, bin_path=bin_path)
    args = ["c", "-t", str(threads)]
    if max_mode:
        args.append("--max")
    if index:
        args.append("--index")
    if aligned:
        args.append("--aligned")
    args += [str(fasta_in), str(gnc_out)]
    be.run(args)
    return Archive(gnc_out, be)


def decompress(
    gnc_in: str | Path,
    fasta_out: str | Path,
    lib_path: str | Path | None = None,
    bin_path: str | Path | None = None,
) -> None:
    _Backend(lib_path=lib_path, bin_path=bin_path).run(["d", str(gnc_in), str(fasta_out)])


def compare(
    arc1: str | Path,
    arc2: str | Path,
    *,
    k: int = 21,
    sketch_size: int = 1000,
    out: str | Path | None = None,
    lib_path: str | Path | None = None,
    bin_path: str | Path | None = None,
    zero_decode: bool = False,
) -> dict[str, Any]:
    be = _Backend(lib_path=lib_path, bin_path=bin_path)
    args = ["compare", str(arc1), str(arc2), "-k", str(k), "-s", str(sketch_size)]
    if zero_decode:
        args.append("--zero-decode")
    if out:
        args += ["--out", str(out)]
    return json.loads(be.run(args))
