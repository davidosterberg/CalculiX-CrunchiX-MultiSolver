#!/usr/bin/env python3
"""Run the native MITC4+ S4 assembly and FRD-topology smoke test."""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASE = "mitc4p_native_s4_patch"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-native-s4-") as temp:
        work = Path(temp)
        shutil.copyfile(HERE / f"{CASE}.inp", work / f"{CASE}.inp")
        result = subprocess.run(
            [str(executable), CASE], cwd=work, capture_output=True, text=True, check=False
        )
        if result.returncode != 0 or "Job finished" not in result.stdout:
            raise AssertionError(
                f"native S4 solver run failed (exit {result.returncode})\n"
                f"{result.stdout}\n{result.stderr}"
            )
        frd = (work / f"{CASE}.frd").read_text(errors="replace")
        if not re.search(r"^\s*-1\s+1\s+9\s+0\s+1\s*$", frd, re.MULTILINE):
            raise AssertionError("FRD file does not contain one 4-node shell topology record")
        if not re.search(r"^\s*-2\s+1\s+2\s+3\s+4\s*$", frd, re.MULTILINE):
            raise AssertionError("FRD topology does not contain the direct S4 connectivity")
        print("PASS mitc4p_native_s4_patch: assembly solved and direct S4 FRD topology was written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
