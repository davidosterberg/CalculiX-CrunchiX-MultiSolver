#!/usr/bin/env python3
"""Measure the US3 penalty-mode frequency and compare its scaling law.

A single equilateral US3 triangle is constrained to retain the rotational
null-mode pattern plus one auxiliary transverse coordinate. The requested
lowest mode is accepted as the penalty mode only when its nodal shape matches
the expected R1/R2 pattern. This catches mode switching as the penalty grows.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


MODE_PATTERN = (math.sqrt(3.0) / 2.0, 0.5, -math.sqrt(3.0) / 2.0, 0.5, 0.0, -1.0)
MODE_ROW = re.compile(r"^\s*1\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)")
NODE_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
    r"\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$"
)


def make_deck(length: float, youngs: float, density: float,
              thickness: float, poisson: float, penalty: float) -> str:
    height = math.sqrt(3.0) * length / 2.0
    lines = [
        "*HEADING",
        "US3 penalized rotational null-mode frequency",
        "*NODE,NSET=ALLNODES",
        "1,0.,0.,0.",
        f"2,{length:.16g},0.,0.",
        f"3,{length / 2.0:.16g},{height:.16g},0.",
        "*ELEMENT,TYPE=US3,ELSET=SHELL",
        "1,1,2,3",
        "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6",
        "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=2",
        f"{thickness:.16g},{penalty:.16g}",
        "*MATERIAL,NAME=MAT",
        "*ELASTIC",
        f"{youngs:.16g},{poisson:.16g}",
        "*DENSITY",
        f"{density:.16g}",
        "*BOUNDARY",
        # Leave U3 at node 1 as an auxiliary massful mode; it is uncoupled
        # from the penalty null vector because the latter has zero shear.
        "1,1,2,0.",
        "1,6,6,0.",
        "2,1,3,0.",
        "2,6,6,0.",
        "3,1,3,0.",
        "3,4,4,0.",
        "3,6,6,0.",
    ]
    for node, dof, coefficient in (
        (1, 4, math.sqrt(3.0) / 2.0),
        (1, 5, 0.5),
        (2, 4, -math.sqrt(3.0) / 2.0),
        (2, 5, 0.5),
    ):
        lines.extend(["*EQUATION", "2", f"{node},{dof},1.,3,5,{coefficient:.16g}"])
    lines.extend(
        [
            "*STEP",
            "*FREQUENCY",
            "1",
            "*NODE PRINT,NSET=ALLNODES",
            "U",
            "*END STEP",
        ]
    )
    return "\n".join(lines) + "\n"


def expected_frequency(length: float, youngs: float, density: float,
                       thickness: float, poisson: float, penalty: float) -> float:
    # For an equilateral triangle, q^T M q = rho*h^3*A/144 for unit q,
    # while the added stiffness is penalty*trace(Db)*A/L^2.
    trace_db = (
        youngs * thickness**3
        * (2.0 + 0.5 * (1.0 - poisson))
        / (12.0 * (1.0 - poisson**2))
    )
    omega_squared = 144.0 * penalty * trace_db / (density * thickness**3 * length**2)
    return math.sqrt(omega_squared) / (2.0 * math.pi)


def read_result(dat: str) -> tuple[float, dict[int, tuple[float, ...]]]:
    heading = dat.find("E I G E N V A L U E   O U T P U T")
    if heading < 0:
        raise RuntimeError("frequency table missing from .dat output")
    mode = None
    for line in dat[heading:].splitlines():
        match = MODE_ROW.match(line)
        if match:
            # The third numeric column is cycles per model time unit.
            mode = float(match.group(3))
            break
    if mode is None:
        raise RuntimeError("no converged eigenfrequency in .dat output")
    marker = "displacements (v(i),i=1..ndof)"
    start = dat.find(marker, heading)
    if start < 0:
        raise RuntimeError("modal displacement output missing; cannot identify mode")
    values = {}
    for line in dat[start:].splitlines()[1:]:
        match = NODE_ROW.match(line)
        if match:
            values[int(match.group(1))] = tuple(float(match.group(i)) for i in range(2, 8))
        elif values:
            break
    if set(values) != {1, 2, 3}:
        raise RuntimeError("incomplete modal displacement output")
    return mode, values


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--length", type=float, default=1.0, help="equilateral triangle side")
    parser.add_argument("--youngs", type=float, default=210000.0)
    parser.add_argument("--density", type=float, default=7.8e-9)
    parser.add_argument("--thickness", type=float, default=0.1)
    parser.add_argument("--poisson", type=float, default=0.3)
    parser.add_argument("--penalty", type=float, default=1.0e-3)
    parser.add_argument("--mode-shape-tolerance", type=float, default=1.0e-4)
    args = parser.parse_args()
    if not args.ccx.is_file():
        parser.error(f"CalculiX executable does not exist: {args.ccx}")
    if min(args.length, args.youngs, args.density, args.thickness, args.penalty) <= 0.0:
        parser.error("length, Young's modulus, density, thickness, and penalty must be positive")
    if not -1.0 < args.poisson < 0.5:
        parser.error("Poisson ratio must be between -1 and 0.5")

    with tempfile.TemporaryDirectory(prefix="ccx-us3-null-frequency-") as temp:
        work = Path(temp)
        (work / "mode.inp").write_text(
            make_deck(args.length, args.youngs, args.density,
                      args.thickness, args.poisson, args.penalty)
        )
        run = subprocess.run(
            [str(args.ccx.resolve()), "mode"], cwd=work,
            capture_output=True, text=True, check=False,
        )
        dat_path = work / "mode.dat"
        if run.returncode or "Job finished" not in run.stdout or not dat_path.is_file():
            print(f"FAIL: CalculiX modal solve failed (exit {run.returncode})")
            print((run.stdout + run.stderr)[-1500:])
            return 1
        try:
            actual, nodal = read_result(dat_path.read_text(errors="replace"))
        except RuntimeError as error:
            print(f"FAIL: {error}")
            return 1

    rotations = tuple(nodal[node][dof] for node, dof in (
        (1, 3), (1, 4), (2, 3), (2, 4), (3, 3), (3, 4)
    ))
    target_norm = math.sqrt(sum(value**2 for value in MODE_PATTERN))
    actual_norm = math.sqrt(sum(value**2 for value in rotations))
    correlation = abs(sum(a * b for a, b in zip(rotations, MODE_PATTERN))) / (
        actual_norm * target_norm
    ) if actual_norm else 0.0
    translation_norm = math.sqrt(sum(nodal[node][dof]**2 for node in range(1, 4) for dof in range(3)))
    shape_ratio = translation_norm / (args.length * actual_norm) if actual_norm else math.inf
    expected = expected_frequency(
        args.length, args.youngs, args.density, args.thickness,
        args.poisson, args.penalty,
    )
    rel_error = abs(actual - expected) / expected
    target_mode = correlation >= 1.0 - args.mode_shape_tolerance and shape_ratio <= args.mode_shape_tolerance
    print(
        f"US3 first mode: {actual:.8g} cycles/time; projected penalty-mode prediction: "
        f"{expected:.8g}; relative frequency difference={rel_error:.3e}"
    )
    print(
        f"mode shape: rotational-pattern correlation={correlation:.8f}; "
        f"translation/rotation ratio={shape_ratio:.3e}; "
        f"{'TARGET MODE' if target_mode else 'MODE SWITCH / NOT TARGET'}"
    )
    print(
        f"parameters: L={args.length:g}, E={args.youngs:g}, rho={args.density:g}, "
        f"h={args.thickness:g}, nu={args.poisson:g}, penalty={args.penalty:g}"
    )
    return 0 if target_mode and rel_error <= 5.0e-5 else 1


if __name__ == "__main__":
    raise SystemExit(main())
