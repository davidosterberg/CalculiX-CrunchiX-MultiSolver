#!/usr/bin/env python3
"""Check US3 objectivity under a finite rigid-body rotation with NLGEOM."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASE = "us3_finite_rigid_rotation"
ANGLE = math.pi / 3.0
AXIS = (0.3, 0.4, math.sqrt(0.75))
REACTION_TOLERANCE = 1.0e-8
DISPLACEMENT_TOLERANCE = 1.0e-10


def read_values(dat_file: Path, node: int, count: int, section: str) -> tuple[float, ...]:
    text = dat_file.read_text(errors="replace")
    marker = "displacements (v(i),i=1..ndof)" if section == "U" else "forces (fx,fy,fz)"
    start = text.find(marker)
    if start < 0:
        raise RuntimeError(f"{section} output section not found in {dat_file}")
    matches = re.finditer(
        rf"^\s*{node}\s+" + r"\s+".join([r"([-+\d.Ee]+)"] * count) + r"\s*$",
        text[start:],
        re.M,
    )
    matches = list(matches)
    if not matches:
        raise RuntimeError(f"node {node} {section} record not found in {dat_file}")
    match = matches[-1]
    return tuple(float(match.group(i)) for i in range(1, count + 1))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-us3-finite-rotation-") as temp:
        work = Path(temp)
        (work / f"{CASE}.inp").write_bytes((HERE / f"{CASE}.inp").read_bytes())
        result = subprocess.run(
            [str(executable), CASE], cwd=work, capture_output=True, text=True, check=False
        )
        if result.returncode != 0:
            print(f"FAIL {CASE}: CalculiX exited {result.returncode}")
            print(result.stdout)
            print(result.stderr)
            return 1

        dat_file = work / f"{CASE}.dat"
        try:
            displacement = read_values(dat_file, 3, 6, "U")
            reactions = [read_values(dat_file, node, 3, "RF") for node in range(1, 4)]
        except RuntimeError as error:
            print(f"FAIL {CASE}: {error}")
            return 1

        x, y, z = AXIS
        c, s = math.cos(ANGLE), math.sin(ANGLE)
        one_minus_c = 1.0 - c
        rotation = (
            (c + x * x * one_minus_c, x * y * one_minus_c - z * s,
             x * z * one_minus_c + y * s),
            (y * x * one_minus_c + z * s, c + y * y * one_minus_c,
             y * z * one_minus_c - x * s),
            (z * x * one_minus_c - y * s, z * y * one_minus_c + x * s,
             c + z * z * one_minus_c),
        )
        expected = (rotation[0][1], rotation[1][1] - 1.0, rotation[2][1])
        if any(abs(actual - target) > DISPLACEMENT_TOLERANCE
               for actual, target in zip(displacement[:2], expected)):
            print(f"FAIL {CASE}: node 3 U1/U2={displacement[:2]}; expected {expected}")
            return 1

        maximum_reaction = max(abs(value) for row in reactions for value in row)
        if maximum_reaction > REACTION_TOLERANCE:
            print(
                f"FAIL {CASE}: maximum reaction {maximum_reaction:.9g} exceeds "
                f"{REACTION_TOLERANCE:.3g}"
            )
            return 1

        print(
            f"PASS {CASE}: node 3 displacement matches rigid rotation; "
            f"maximum reaction={maximum_reaction:.3g}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
