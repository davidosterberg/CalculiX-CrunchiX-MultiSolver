#!/usr/bin/env python3
"""Analytical tapered cantilever check for native MITC3+ and MITC4+."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


LENGTH = 1000.0
WIDTH = 100.0
ROOT_THICKNESS = 20.0
TIP_THICKNESS = 10.0
YOUNGS_MODULUS = 210000.0
DENSITY = 7.8e-9  # tonne/mm^3; consistent with N, mm, and seconds
GRAVITY = 9810.0  # mm/s^2
TIP_LOAD = 1000.0
FLOAT = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?"


def make_deck(element: str, nx: int, ny: int) -> str:
    row = nx + 1
    coordinates = [
        (LENGTH * i / nx, WIDTH * j / ny)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    nodes = "".join(
        f"{i + 1},{x:.12g},{y:.12g},0.\n"
        for i, (x, y) in enumerate(coordinates)
    )
    quads = []
    for j in range(ny):
        for i in range(nx):
            bl = j * row + i
            quads.append((bl, bl + 1, bl + row + 1, bl + row))

    if element == "MITC3+":
        triangles = []
        for bl, br, tr, tl in quads:
            triangles.extend(((bl, br, tr), (bl, tr, tl)))
        topology = "*ELEMENT,TYPE=S3,ELSET=SHELL\n" + "".join(
            f"{i},{a + 1},{b + 1},{c + 1}\n"
            for i, (a, b, c) in enumerate(triangles, 1)
        )
    else:
        topology = "*ELEMENT,TYPE=S4,ELSET=SHELL\n" + "".join(
            f"{i},{a + 1},{b + 1},{c + 1},{d + 1}\n"
            for i, (a, b, c, d) in enumerate(quads, 1)
        )

    section = (
        f"*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,NODAL THICKNESS,FORM={element}\n"
        f"{ROOT_THICKNESS:g}\n"
    )
    thickness = "*NODAL THICKNESS\n" + "".join(
        f"{j * row + i + 1},{ROOT_THICKNESS + (TIP_THICKNESS - ROOT_THICKNESS) * i / nx:.12g}\n"
        for j in range(ny + 1)
        for i in range(nx + 1)
    )
    clamp = "".join(f"{j * row + 1},1,6,0.\n" for j in range(ny + 1))
    tip_loads = "".join(
        f"{j * row + nx + 1},3,{-TIP_LOAD * (0.5 if j in (0, ny) else 1.0) / ny:.12g}\n"
        for j in range(ny + 1)
    )
    return (
        f"*HEADING\nTapered cantilever {element}, {nx}x{ny}\n"
        f"*NODE,NSET=ALL\n{nodes}{topology}{section}{thickness}"
        "*MATERIAL,NAME=MAT\n*ELASTIC\n"
        f"{YOUNGS_MODULUS:g},0.3\n*DENSITY\n{DENSITY:.12g}\n"
        "*STEP\n*STATIC\n1.,1.,1.e-8,1.\n*BOUNDARY\n"
        f"{clamp}*CLOAD\n{tip_loads}*DLOAD\n"
        "SHELL,GRAV,9810.,0.,0.,-1.\n"
        "*NODE PRINT,NSET=ALL\nU,RF\n"
        "*NODE FILE,OUTPUT=2D\nU,RF\n"
        "*EL FILE,OUTPUT=2D\nS,SMID,SNEG,SPOS\n*END STEP\n"
    )


def dat_block(text: str, heading: str) -> dict[int, list[float]]:
    match = re.search(rf"{heading}[^\n]*\n(.*?)(?=\n\s*\n|\Z)", text, re.S | re.I)
    if match is None:
        raise AssertionError(f"missing {heading} in .dat output")
    values = {}
    for line in match.group(1).splitlines():
        found = re.match(rf"\s*(\d+)\s+((?:{FLOAT}\s*)+)$", line)
        if found:
            values[int(found.group(1))] = [float(v) for v in re.findall(FLOAT, found.group(2))]
    return values


def frd_field(text: str, name: str) -> dict[int, list[float]]:
    match = re.search(rf"^\s*-4\s+{name}\b.*$", text, re.M)
    if match is None:
        raise AssertionError(f"missing FRD field {name}")
    end = text.find(" -3", match.end())
    block = text[match.end():] if end < 0 else text[match.end():end]
    result = {}
    for node, row in re.findall(r"^\s*-1\s+(\d+)(.*)$", block, re.M):
        result[int(node)] = [float(v) for v in re.findall(FLOAT, row)]
    return result


def references() -> tuple[float, float, float]:
    """Return weight, downward tip deflection, and root outer-fiber stress."""
    # Composite Simpson integration is ample for the smooth 1-D beam reference.
    n = 4000
    dx = LENGTH / n
    h = lambda x: ROOT_THICKNESS + (TIP_THICKNESS - ROOT_THICKNESS) * x / LENGTH
    q = lambda x: DENSITY * GRAVITY * WIDTH * h(x)
    weight = WIDTH * DENSITY * GRAVITY * LENGTH * (ROOT_THICKNESS + TIP_THICKNESS) / 2
    tip_deflection_load = 0.0
    tip_deflection_weight = 0.0
    weight_moment = 0.0
    for i in range(n + 1):
        x = i * dx
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        inertia = WIDTH * h(x) ** 3 / 12
        tip_deflection_load += w * TIP_LOAD * (LENGTH - x) ** 2 / (YOUNGS_MODULUS * inertia)
        # M(x) from the linearly varying self-weight over [x,L].
        # Integrate the remaining load with a closed-form first moment.
        slope = (TIP_THICKNESS - ROOT_THICKNESS) / LENGTH
        q0 = DENSITY * GRAVITY * WIDTH * h(x)
        q1 = DENSITY * GRAVITY * WIDTH * slope
        remaining = LENGTH - x
        moment = q0 * remaining**2 / 2 + q1 * remaining**3 / 3
        tip_deflection_weight += w * (LENGTH - x) * moment / (YOUNGS_MODULUS * inertia)
        weight_moment += w * q(x) * x
    tip_deflection = (tip_deflection_load + tip_deflection_weight) * dx / 3
    weight_moment *= dx / 3
    root_moment = TIP_LOAD * LENGTH + weight_moment
    root_stress = 6 * root_moment / (WIDTH * ROOT_THICKNESS**2)
    return weight, tip_deflection, root_stress


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    parser.add_argument("--nx", type=int, default=20)
    parser.add_argument("--ny", type=int, default=4)
    parser.add_argument("--elements", nargs="+", choices=("MITC3+", "MITC4+"),
                        default=("MITC3+", "MITC4+"))
    parser.add_argument("--tolerance", type=float, default=0.1)
    parser.add_argument("--weight-tolerance", type=float, default=0.01,
                        help="relative tolerance for the gravity resultant")
    args = parser.parse_args()
    if args.nx < 2 or args.ny < 2 or args.ny % 2:
        parser.error("--nx must be >=2 and --ny must be an even integer >=2")
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable not found: {executable}")

    expected_weight, expected_tip, expected_stress = references()
    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-nodal-thickness-taper-") as temp:
        work = Path(temp)
        row = args.nx + 1
        root_nodes = {j * row + 1 for j in range(args.ny + 1)}
        tip_node = (args.ny // 2) * row + args.nx + 1
        for element in args.elements:
            case = element.lower().replace("+", "p")
            (work / f"{case}.inp").write_text(make_deck(element, args.nx, args.ny))
            run = subprocess.run([str(executable), case], cwd=work,
                                 capture_output=True, text=True, check=False)
            if run.returncode != 0 or "Job finished" not in run.stdout:
                failures.append(f"{element}: solver failed\n{run.stdout}\n{run.stderr}")
                continue
            dat = (work / f"{case}.dat").read_text(errors="replace")
            displacements = dat_block(dat, r"displacements\s*\(.*?\)")
            reactions = dat_block(dat, r"forces\s*\(.*?\)")
            actual_tip = -displacements[tip_node][2]
            # CalculiX documents RF as reaction plus applied nodal load. At
            # prescribed DOFs, these contributions cancel; RF therefore omits
            # the loaded root-node share. Restore the first-edge gravity share
            # to recover the beam's total weight.
            root_edge_weight = (
                DENSITY * GRAVITY * WIDTH * (LENGTH / args.nx)
                * ROOT_THICKNESS / 2.0
            )
            actual_weight = (
                sum(reactions[node][2] for node in root_nodes)
                - TIP_LOAD + root_edge_weight
            )
            frd = (work / f"{case}.frd").read_text(errors="replace")
            sneg = frd_field(frd, "STRNEG")
            spos = frd_field(frd, "STRPOS")
            center_root = (args.ny // 2) * row + 1
            root_stresses = [abs(field[center_root][0])
                             for field in (sneg, spos) if center_root in field]
            actual_stress = max(root_stresses, default=float("nan"))
            values = (
                ("weight", actual_weight, expected_weight, args.weight_tolerance),
                ("tip displacement", actual_tip, expected_tip, args.tolerance),
                ("root surface stress", actual_stress, expected_stress, args.tolerance),
            )
            for label, actual, expected, tolerance in values:
                error = abs(actual - expected) / max(abs(expected), 1e-30)
                print(f"{element} {label}: solver={actual:.8g}, beam={expected:.8g}, error={error:.3%}")
                if not math.isfinite(error) or error > tolerance:
                    failures.append(f"{element}: {label} relative error {error:.3%} exceeds {tolerance:.3%}")

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    print("PASS tapered cantilever: weight, tip displacement, and root stress")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
