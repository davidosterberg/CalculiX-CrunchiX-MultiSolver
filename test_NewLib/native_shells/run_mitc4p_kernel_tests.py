#!/usr/bin/env python3
"""Compile and run focused MITC4+ element-kernel checks."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = ROOT.parent / "work"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gfortran", default=shutil.which("gfortran"))
    args = parser.parse_args()
    if not args.gfortran:
        parser.error("gfortran was not found; pass --gfortran explicitly")

    WORK.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mitc4p-kernel-", dir=WORK) as temp_dir:
        exe = Path(temp_dir) / "mitc4p_kernel_probe.exe"
        command = [
            args.gfortran,
            "-ffixed-line-length-none",
            "-o",
            str(exe),
            str(HERE / "mitc4p_kernel_probe.f"),
            str(ROOT / "src" / "mitc4p_sub.f"),
            str(ROOT / "src" / "mitc_iso_section.f"),
        ]
        subprocess.run(command, check=True)
        subprocess.run([str(exe)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
