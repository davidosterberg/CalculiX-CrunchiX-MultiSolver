#!/usr/bin/env python3
"""Compile and run focused MITC3+ interpolation checks."""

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
    with tempfile.TemporaryDirectory(prefix="mitc3p-kernel-", dir=WORK) as temp:
        exe = Path(temp) / "mitc3p_kernel_probe.exe"
        subprocess.run(
            [args.gfortran, "-ffixed-line-length-none", "-o", str(exe),
              str(HERE / "mitc3p_kernel_probe.f"),
              str(ROOT / "src" / "mitc3p_sub.f"),
              str(ROOT / "src" / "rotationvectorinv.f"),
              str(ROOT / "src" / "rotationvector.f")],
            check=True,
        )
        subprocess.run([str(exe)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
