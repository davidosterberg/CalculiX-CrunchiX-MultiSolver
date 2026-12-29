#!/usr/bin/env python3
"""Run US45 element smoke probes and check solver completion."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = (
    "us45_transverse_dof",
    "us45_rotation_dof",
    "us45_membrane_patch",
    "us45_rigid_body_motion",
    "us45_inplane_rigid_rotation",
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-us45-") as temp:
        work = Path(temp)
        for case in CASES:
            shutil.copyfile(HERE / f"{case}.inp", work / f"{case}.inp")
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                failures.append(
                    f"{case}: solver did not finish (exit {result.returncode})\n"
                    f"{result.stdout}\n{result.stderr}"
                )
                continue
            dat_file = work / f"{case}.dat"
            if not dat_file.is_file() or dat_file.stat().st_size == 0:
                failures.append(f"{case}: solver finished without a nonempty .dat result")
            else:
                print(f"PASS {case}: solver completed")

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
