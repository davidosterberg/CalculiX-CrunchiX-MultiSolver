#!/usr/bin/env python3
"""Finite-difference the production US3 J2 thickness correction helper."""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
NAMES = (
    "us3_j2_plane_stress",
    "us3_j2_hardening",
    "us3_solve4",
    "us3_thickness_value",
    "us3_j2_shell_terms",
    "us3_thickness_quadrature",
)


def extract_routines(source: str) -> str:
    routines = []
    for name in NAMES:
        match = re.search(
            rf"^      SUBROUTINE {name}\(.*?^      END\s*$",
            source,
            re.IGNORECASE | re.MULTILINE | re.DOTALL,
        )
        if not match:
            raise RuntimeError(f"production routine {name} not found in src/us3_sub.f")
        routines.append(match.group(0))
    return "\n".join(routines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fc", default="gfortran", help="Fortran compiler")
    args = parser.parse_args()
    source = (ROOT / "src/us3_sub.f").read_text(errors="replace")
    driver = Path(__file__).with_name("us3_j2_tangent_driver.f90")
    with tempfile.TemporaryDirectory(prefix="ccx-us3-j2-tangent-") as temp:
        work = Path(temp)
        routines = work / "us3_j2_test_routines.f"
        exe = work / ("us3_j2_tangent_driver.exe" if os.name == "nt" else "us3_j2_tangent_driver")
        routines.write_text(extract_routines(source))
        compile_result = subprocess.run(
            [args.fc, "-O0", "-fcheck=all", str(routines), str(driver), "-o", str(exe)],
            text=True,
            capture_output=True,
            check=False,
        )
        if compile_result.returncode:
            print(compile_result.stdout, end="")
            print(compile_result.stderr, end="")
            return compile_result.returncode
        result = subprocess.run([str(exe)], text=True, capture_output=True, check=False)
        print(result.stdout, end="")
        print(result.stderr, end="")
        return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
