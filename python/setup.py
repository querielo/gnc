"""Build helper for pygnc wheels with optional bundled libgnc shared library."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

from setuptools import setup
from setuptools.dist import Distribution


class _BinaryDist(Distribution):
    def has_ext_modules(self) -> bool:
        return bool(os.environ.get("PYGNC_BUNDLE_LIB"))


def _maybe_bundle_libgnc() -> None:
    if not os.environ.get("PYGNC_BUNDLE_LIB"):
        return
    py_dir = Path(__file__).resolve().parent
    repo_root = py_dir.parent
    pkg_dir = py_dir / "pygnc"
    build_dir = py_dir / "_cmake_wheel_build"

    cmake_args = [
        "cmake",
        "-S", str(repo_root),
        "-B", str(build_dir),
        "-DGNC_NATIVE_OPT=OFF",
        "-DGNC_BUILD_SHARED=ON",
        "-DGNC_FETCH_DEPS=ON",
    ]
    if sys.platform != "win32":
        cmake_args.append("-DCMAKE_BUILD_TYPE=Release")
    subprocess.run(cmake_args, check=True)

    build_cmd = ["cmake", "--build", str(build_dir), "--target", "libgnc", "-j"]
    if sys.platform == "win32":
        build_cmd += ["--config", "Release"]
    subprocess.run(build_cmd, check=True)

    candidates = [
        build_dir / "Release" / "gnc.dll",
        build_dir / "libgnc.so",
        build_dir / "libgnc.dylib",
    ]
    copied = False
    for cand in candidates:
        if cand.is_file():
            shutil.copy2(cand, pkg_dir / cand.name)
            copied = True
    if not copied:
        raise RuntimeError(f"libgnc build artifact not found in {build_dir}")


_maybe_bundle_libgnc()

setup(
    distclass=_BinaryDist,
    package_data={"pygnc": ["*.so", "*.dylib", "*.dll"]},
    include_package_data=True,
)
