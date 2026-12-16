#!/usr/bin/env python3
"""Extract one-element tangents and test rigid-body stiffness modes.

Use a CalculiX executable whose ASCII FRD general-vector output retains double
precision. The stock FRD writer rounds the six-component reaction vector too
aggressively to classify the near-zero spectrum reliably.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np


ELEMENTS = ("US3", "US45")
E = 210000.0
NU = 0.3
THICKNESS = 0.1
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?")


def model(element: str, penalty: float = 0.0) -> tuple[np.ndarray, list[str]]:
    if element == "US3":
        coords = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, math.sqrt(3.0) / 2.0, 0.0]]
        )
        lines = [
            "*ELEMENT,TYPE=US3,ELSET=SHELL",
            "1,1,2,3",
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6",
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=2",
            f"{THICKNESS:g},{penalty:.12g}",
        ]
    else:
        coords = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
        )
        lines = [
            "*ELEMENT,TYPE=US45,ELSET=SHELL",
            "1,1,2,3,4",
            "*USER ELEMENT,TYPE=US45,NODES=4,INTEGRATION POINTS=12,MAXDOF=6",
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1",
            f"{THICKNESS:g}",
        ]
    return coords, lines


def tangent_column_deck(
    element: str, coords: np.ndarray, column: int, penalty: float
) -> str:
    lines = ["*HEADING", f"{element} stiffness column {column}", "*NODE,NSET=ALLNODES"]
    lines.extend(
        f"{node},{x:.16g},{y:.16g},{z:.16g}"
        for node, (x, y, z) in enumerate(coords, 1)
    )
    _, element_lines = model(element, penalty)
    lines.extend(element_lines)
    lines.extend(
        [
            "*MATERIAL,NAME=MAT",
            "*ELASTIC",
            f"{E:g},{NU:g}",
            "*STEP",
            "*STATIC",
            "1.,1.,1.e-8,1.",
            "*BOUNDARY",
        ]
    )
    for node in range(len(coords)):
        for dof in range(6):
            prescribed = 1.0 if node * 6 + dof == column else 0.0
            lines.append(f"{node + 1},{dof + 1},{dof + 1},{prescribed:g}")
    lines.extend(["*NODE FILE,NSET=ALLNODES", "U,RF", "*END STEP"])
    return "\n".join(lines) + "\n"


def read_force_vector(frd: Path, node_count: int) -> np.ndarray:
    text = frd.read_text(errors="replace")
    start = text.rfind("-4  FORC")
    if start < 0:
        raise RuntimeError(f"missing FRD force vector in {frd.name}")
    end = text.find("\n -3", start)
    block = text[start : end if end >= 0 else None]
    result = np.zeros((node_count, 6), dtype=float)
    for line in block.splitlines():
        if not line.startswith(" -1"):
            continue
        fields = NUMBER.findall(line[3:])
        if len(fields) >= 7:
            node = int(fields[0])
            if 1 <= node <= node_count:
                result[node - 1] = [float(value) for value in fields[1:7]]
    return result.ravel()


def rigid_basis(coords: np.ndarray, length_scale: float) -> np.ndarray:
    modes = []
    for axis in np.eye(3):
        mode = np.zeros((len(coords), 6))
        mode[:, :3] = axis
        modes.append(mode.ravel())
    center = coords.mean(axis=0)
    for axis in np.eye(3):
        mode = np.zeros((len(coords), 6))
        for node, point in enumerate(coords):
            mode[node, :3] = np.cross(axis, point - center) / length_scale
            mode[node, 3:] = axis
        modes.append(mode.ravel())
    q, _ = np.linalg.qr(np.column_stack(modes))
    return q[:, :6]


def check_element(
    executable: Path,
    element: str,
    work_dir: Path,
    tolerance: float,
    penalty: float,
) -> bool:
    coords, _ = model(element)
    node_count = len(coords)
    ndof = 6 * node_count
    xy = coords[:, :2]
    area = 0.5 * abs(
        np.dot(xy[:, 0], np.roll(xy[:, 1], -1))
        - np.dot(xy[:, 1], np.roll(xy[:, 0], -1))
    )
    characteristic_length = math.sqrt(area)
    tangent = np.zeros((ndof, ndof))

    with tempfile.TemporaryDirectory(prefix=f"{element.lower()}-stiffness-", dir=work_dir) as temp:
        run_dir = Path(temp)
        for column in range(ndof):
            job = f"col_{column:02d}"
            (run_dir / f"{job}.inp").write_text(
                tangent_column_deck(element, coords, column, penalty)
            )
            run = subprocess.run(
                [str(executable), job],
                cwd=run_dir,
                capture_output=True,
                text=True,
                check=False,
            )
            frd = run_dir / f"{job}.frd"
            if run.returncode or "Job finished" not in run.stdout or not frd.is_file():
                print(f"FAIL {element}: solver failed for tangent column {column + 1}")
                print((run.stdout + run.stderr)[-1000:])
                return False
            tangent[:, column] = read_force_vector(frd, node_count)

    # Transform translations to length-normalized coordinates; rotations remain radians.
    dof_scale = np.tile([characteristic_length] * 3 + [1.0] * 3, node_count)
    tangent *= dof_scale[:, None]
    tangent *= dof_scale[None, :]
    norm = np.linalg.norm(tangent, ord=2)
    if norm == 0.0 or not np.isfinite(norm):
        print(f"FAIL {element}: invalid extracted tangent")
        return False

    asymmetry = np.linalg.norm(tangent - tangent.T, ord=2) / norm
    symmetric = 0.5 * (tangent + tangent.T)
    rigid = rigid_basis(coords, characteristic_length)
    rigid_residuals = np.linalg.norm(symmetric @ rigid, axis=0) / norm

    complete, _ = np.linalg.qr(rigid, mode="complete")
    complement = complete[:, 6:].T @ symmetric @ complete[:, 6:]
    complement_values, complement_vectors = np.linalg.eigh(complement)
    complement_eigenvalues = complement_values / norm
    zero_complement_modes = int(np.count_nonzero(np.abs(complement_eigenvalues) <= tolerance))
    positive = bool(np.all(complement_eigenvalues > tolerance))
    rigid_ok = bool(np.all(rigid_residuals <= tolerance))
    symmetric_ok = asymmetry <= tolerance
    passed = symmetric_ok and rigid_ok and positive and zero_complement_modes == 0

    print(
        f"{'PASS' if passed else 'FAIL'} {element} penalty={penalty:g}: "
        f"asymmetry/max|K|={asymmetry:.3e}; "
        f"max rigid residual={np.max(rigid_residuals):.3e}; "
        f"zero modes in rigid complement={zero_complement_modes}; "
        f"minimum complementary eigenvalue/max|K|={complement_eigenvalues[0]:.3e}"
    )
    print("  six rigid-mode residuals:", " ".join(f"{x:.2e}" for x in rigid_residuals))
    if zero_complement_modes:
        mode = dof_scale * (complete[:, 6:] @ complement_vectors[:, 0])
        mode /= np.max(np.abs(mode))
        print("  extra zero-mode nodal DOFs (U1 U2 U3 R1 R2 R3):")
        for node, values in enumerate(mode.reshape(node_count, 6), 1):
            print(f"    {node}: " + " ".join(f"{value:+.6f}" for value in values))
    return passed


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="high-precision FRD CalculiX executable")
    parser.add_argument("--elements", nargs="+", choices=ELEMENTS, default=ELEMENTS)
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--tolerance", type=float, default=1.0e-10)
    parser.add_argument("--penalty", type=float, default=0.0,
                        help="US3 dimensionless null-mode penalty factor")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if args.penalty < 0.0:
        parser.error("--penalty must be nonnegative")
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")
    approved_temp = Path.home() / "AppData" / "Local" / "Temp" / "opencode"
    work_dir = args.work_dir.resolve() if args.work_dir else (
        approved_temp if approved_temp.is_dir() else Path(tempfile.gettempdir())
    )
    if not work_dir.is_dir():
        parser.error(f"work directory does not exist: {work_dir}")
    failures = 0
    for element in args.elements:
        failures += not check_element(
            executable, element, work_dir, args.tolerance,
            args.penalty if element == "US3" else 0.0,
        )
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
