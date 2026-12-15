#!/usr/bin/env python3
"""Check shared-node membrane-patch reactions for US3, US45, and S4."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = (
    "us3_multielement_membrane_patch",
    "us45_multielement_membrane_patch",
    "s4_multielement_membrane_patch",
)
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$")
EXPECTED = {
    1: (-11.5384615385, -3.4615384615, 0.0),
    2: (0.0, -6.9230769231, 0.0),
    3: (11.5384615385, -3.4615384615, 0.0),
    4: (-11.5384615385, 3.4615384615, 0.0),
    5: (0.0, 6.9230769231, 0.0),
    6: (11.5384615385, 3.4615384615, 0.0),
}


def reaction_rows(text: str) -> dict[int, tuple[float, float, float]]:
    lines = text.splitlines()
    start = next((index + 1 for index, line in enumerate(lines) if "forces (" in line), None)
    if start is None:
        raise AssertionError("missing nodal force output")
    found = {}
    for line in lines[start:]:
        match = ROW.match(line)
        if match:
            found[int(match.group(1))] = tuple(float(value) for value in match.groups()[1:])
        elif found:
            break
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--tolerance", type=float, default=2.e-5)
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-multielement-patch-") as temp:
        work = Path(temp)
        for case in CASES:
            shutil.copyfile(HERE / f"{case}.inp", work / f"{case}.inp")
            run = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if run.returncode != 0 or "Job finished" not in run.stdout:
                failures.append(f"{case}: solver failed with exit {run.returncode}\n{run.stdout}\n{run.stderr}")
                continue
            dat = work / f"{case}.dat"
            if not dat.is_file() or dat.stat().st_size == 0:
                failures.append(f"{case}: missing or empty .dat output")
                continue
            actual = reaction_rows(dat.read_text(errors="replace"))
            if actual.keys() != EXPECTED.keys():
                failures.append(f"{case}: expected nodes 1-6, got {sorted(actual)}")
                continue
            worst = max(
                abs(actual[node][component] - EXPECTED[node][component])
                for node in EXPECTED
                for component in range(3)
            )
            if not math.isfinite(worst) or worst > args.tolerance:
                failures.append(f"{case}: maximum nodal-reaction error {worst:.6g}")
            else:
                print(f"PASS {case}: shared-node reactions match the analytical patch")

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
