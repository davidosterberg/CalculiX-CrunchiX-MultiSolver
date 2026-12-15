#!/usr/bin/env python3
"""Run S4 membrane and infinitesimal rigid-motion regression probes."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = ("s4_membrane_patch", "s4_rigid_body_tilt", "s4_inplane_rigid_rotation")
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$")


def rows(section: str) -> dict[int, tuple[float, float, float]]:
    values = {}
    for line in section.splitlines():
        match = ROW.match(line)
        if match:
            node = int(match.group(1))
            values[node] = tuple(float(value) for value in match.groups()[1:])
    return values


def result_block(text: str, heading: str) -> dict[int, tuple[float, float, float]]:
    lines = text.splitlines()
    start = next((index + 1 for index, line in enumerate(lines) if heading in line), None)
    if start is None:
        raise AssertionError(f"missing {heading!r} output")
    found = {}
    for line in lines[start:]:
        match = ROW.match(line)
        if match:
            found[int(match.group(1))] = tuple(float(value) for value in match.groups()[1:])
        elif found:
            break
    return found


def check_close(actual, expected, tolerance: float, label: str) -> None:
    if actual.keys() != expected.keys():
        raise AssertionError(f"{label}: expected nodes {sorted(expected)}, got {sorted(actual)}")
    worst = max(
        (abs(actual[node][i] - expected[node][i]) for node in expected for i in range(3)),
        default=0.0,
    )
    if not math.isfinite(worst) or worst > tolerance:
        raise AssertionError(f"{label}: maximum component error {worst:.6g} exceeds {tolerance:g}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    expected_membrane = {
        1: (-11.5384615, -3.4615385, 0.0),
        2: (11.5384615, -3.4615385, 0.0),
        3: (11.5384615, 3.4615385, 0.0),
        4: (-11.5384615, 3.4615385, 0.0),
    }
    with tempfile.TemporaryDirectory(prefix="ccx-s4-regression-") as temp:
        work = Path(temp)
        outputs = {}
        for case in CASES:
            shutil.copyfile(HERE / f"{case}.inp", work / f"{case}.inp")
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                raise AssertionError(
                    f"{case}: solver failed (exit {result.returncode})\n"
                    f"{result.stdout}\n{result.stderr}"
                )
            dat = work / f"{case}.dat"
            if not dat.is_file() or dat.stat().st_size == 0:
                raise AssertionError(f"{case}: missing or empty .dat output")
            outputs[case] = dat.read_text(errors="replace")

    membrane_rf = result_block(outputs["s4_membrane_patch"], "forces (")
    check_close(membrane_rf, expected_membrane, 2.e-5, "membrane-patch reactions")
    print("PASS s4_membrane_patch: nodal reactions match plane-stress constant-strain reference")

    zero_rf = {node: (0.0, 0.0, 0.0) for node in range(1, 5)}
    for case in ("s4_rigid_body_tilt", "s4_inplane_rigid_rotation"):
        reactions = result_block(outputs[case], "forces (")
        check_close(reactions, zero_rf, 1.e-8, f"{case} reactions")
        print(f"PASS {case}: maximum rigid-motion reaction is within tolerance")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
