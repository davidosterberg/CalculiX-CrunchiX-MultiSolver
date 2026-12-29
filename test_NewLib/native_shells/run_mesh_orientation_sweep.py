#!/usr/bin/env python3
"""Measure US3 transverse-bending sensitivity to triangle orientation.

The cantilever geometry, clamp, and end moment remain fixed. The cases change
only the diagonal pattern used to split each rectangular cell, rotating the
triangular element orientations relative to the transverse bending field.
"""

from __future__ import annotations

import argparse
import math
import subprocess
import tempfile
from pathlib import Path

import run_out_of_plane_bending as bending


DIAGONALS = ("bl-tr", "br-tl", "checkerboard")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--nx", type=int, default=8, help="elements along cantilever")
    parser.add_argument("--ny", type=int, default=2, help="elements across width; must be even")
    parser.add_argument("--penalty", type=float, default=0.0,
                        help="US3 dimensionless null-mode penalty factor")
    args = parser.parse_args()
    if args.nx < 1 or args.ny < 2 or args.ny % 2:
        parser.error("--nx must be positive and --ny must be a positive even number >= 2")
    if args.penalty < 0.0:
        parser.error("--penalty must be nonnegative")
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    inertia = bending.WIDTH * bending.THICKNESS**3 / 12.0
    reference = -bending.END_MOMENT * bending.LENGTH**2 / (
        2.0 * bending.YOUNGS_MODULUS * inertia
    )
    tip_node = (args.ny // 2) * (args.nx + 1) + args.nx + 1
    tip_values = {}
    with tempfile.TemporaryDirectory(prefix="ccx-transverse-orientation-") as temp:
        work = Path(temp)
        for diagonal in DIAGONALS:
            case = f"us3_transverse_{diagonal}"
            (work / f"{case}.inp").write_text(
                bending.make_deck("US3", args.nx, args.ny, diagonal, args.penalty)
            )
            run = subprocess.run(
                [str(executable), case], cwd=work,
                capture_output=True, text=True, check=False,
            )
            dat = work / f"{case}.dat"
            if run.returncode or "Job finished" not in run.stdout or not dat.is_file():
                print(
                    f"FAIL {case}: solver failed (exit {run.returncode})\n"
                    f"{(run.stdout + run.stderr)[-1500:]}"
                )
                return 1
            displacements = bending.displacement_rows(dat.read_text(errors="replace"))
            if tip_node not in displacements:
                print(f"FAIL {case}: missing centreline tip node {tip_node}")
                return 1
            tip = displacements[tip_node][2]
            tip_values[diagonal] = tip
            relative_error = abs(tip - reference) / abs(reference)
            print(
                f"{diagonal}: centreline tip U3={tip:.8g}; "
                f"beam-reference error={relative_error:.6%}"
            )

    orientation_delta = (
        max(tip_values.values()) - min(tip_values.values())
    ) / abs(reference)
    print(
        f"US3 transverse mesh-orientation delta: {orientation_delta:.6%} "
        f"of beam reference; mesh={args.nx}x{args.ny}, penalty={args.penalty:g}"
    )
    return 0 if all(math.isfinite(value) for value in tip_values.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
