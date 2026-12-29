#!/usr/bin/env python3
"""Check a shell cantilever under end moment against Euler-Bernoulli theory."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


ELEMENTS = ("US3", "US45", "S4")
LENGTH = 10.0
WIDTH = 2.0
THICKNESS = 0.1
YOUNGS_MODULUS = 210000.0
END_MOMENT = 0.01
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)")


def make_deck(
    element: str, nx: int, ny: int, diagonal: str = "bl-tr", penalty: float = 0.0
) -> str:
    row_width = nx + 1
    coords = [
        (LENGTH * i / nx, WIDTH * j / ny)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    node_text = "".join(
        f"{node},{x:.12g},{y:.12g},0.\n"
        for node, (x, y) in enumerate(coords, 1)
    )
    quads = []
    for j in range(ny):
        for i in range(nx):
            bl = j * row_width + i
            quads.append((bl, bl + 1, bl + row_width + 1, bl + row_width))

    if element == "US3":
        triangles = []
        for cell, (bl, br, tr, tl) in enumerate(quads):
            if diagonal == "bl-tr":
                triangles.extend(((bl, br, tr), (bl, tr, tl)))
            elif diagonal == "br-tl":
                triangles.extend(((bl, br, tl), (br, tr, tl)))
            elif diagonal == "checkerboard":
                cell_i = cell % nx
                cell_j = cell // nx
                if (cell_i + cell_j) % 2 == 0:
                    triangles.extend(((bl, br, tr), (bl, tr, tl)))
                else:
                    triangles.extend(((bl, br, tl), (br, tr, tl)))
            else:
                raise ValueError(f"unknown triangle diagonal: {diagonal}")
        connectivity = "*ELEMENT,TYPE=US3,ELSET=SHELL\n" + "".join(
            f"{index},{a + 1},{b + 1},{c + 1}\n"
            for index, (a, b, c) in enumerate(triangles, 1)
        )
        section = (
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=2\n"
        )
    elif element == "US45":
        connectivity = "*ELEMENT,TYPE=US45,ELSET=SHELL\n" + "".join(
            f"{index},{','.join(str(node + 1) for node in quad)}\n"
            for index, quad in enumerate(quads, 1)
        )
        section = (
            "*USER ELEMENT,TYPE=US45,NODES=4,INTEGRATION POINTS=12,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n"
        )
    else:
        connectivity = "*ELEMENT,TYPE=S4,ELSET=SHELL\n" + "".join(
            f"{index},{','.join(str(node + 1) for node in quad)}\n"
            for index, quad in enumerate(quads, 1)
        )
        section = "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT\n"

    section_values = f"{THICKNESS:g},{penalty:.12g}\n" if element == "US3" else f"{THICKNESS:g}\n"

    clamp = "*BOUNDARY\n" + "".join(
        f"{j * row_width + 1},1,6,0.\n" for j in range(ny + 1)
    )
    loads = "*CLOAD\n" + "".join(
        f"{j * row_width + nx + 1},5,{END_MOMENT * (0.5 if j in (0, ny) else 1.0) / ny:.12g}\n"
        for j in range(ny + 1)
    )
    return (
        f"*HEADING\n{element} out-of-plane cantilever bending, {nx}x{ny}\n"
        "*NODE,NSET=ALLNODES\n" + node_text + connectivity + section
        + section_values + f"*MATERIAL,NAME=MAT\n*ELASTIC\n{YOUNGS_MODULUS:g},0.3\n"
        + "*STEP\n*STATIC\n1.,1.,1.e-8,1.\n" + clamp + loads
        + "*NODE PRINT,NSET=ALLNODES\nU\n*END STEP\n"
    )


def displacement_rows(text: str) -> dict[int, tuple[float, float, float]]:
    lines = text.splitlines()
    start = next((i + 1 for i, line in enumerate(lines) if "displacements (" in line), None)
    if start is None:
        raise AssertionError("missing nodal displacement output")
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
    parser.add_argument("--nx", type=int, default=8, help="elements along cantilever")
    parser.add_argument("--ny", type=int, default=2, help="elements across width; must be even")
    parser.add_argument("--elements", nargs="+", choices=ELEMENTS, default=ELEMENTS)
    parser.add_argument(
        "--diagonal", choices=("bl-tr", "br-tl", "checkerboard"), default="bl-tr"
    )
    parser.add_argument("--relative-tolerance", type=float, default=0.05)
    parser.add_argument("--penalty", type=float, default=0.0,
                        help="US3 dimensionless null-mode penalty factor")
    args = parser.parse_args()
    if args.nx < 1 or args.ny < 1 or args.ny % 2:
        parser.error("--nx must be positive and --ny must be a positive even number")
    if args.penalty < 0.0:
        parser.error("--penalty must be nonnegative")
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    inertia = WIDTH * THICKNESS**3 / 12.0
    expected_tip = -END_MOMENT * LENGTH**2 / (2.0 * YOUNGS_MODULUS * inertia)
    tip_node = (args.ny // 2) * (args.nx + 1) + args.nx + 1
    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-out-of-plane-bend-") as temp:
        work = Path(temp)
        for element in args.elements:
            case = f"{element.lower()}_oop_bend"
            (work / f"{case}.inp").write_text(
                make_deck(
                    element, args.nx, args.ny, args.diagonal,
                    args.penalty if element == "US3" else 0.0,
                )
            )
            run = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            dat = work / f"{case}.dat"
            if run.returncode != 0 or "Job finished" not in run.stdout or not dat.is_file():
                failures.append(f"{element}: solver failed (exit {run.returncode})")
                continue
            displacements = displacement_rows(dat.read_text(errors="replace"))
            if tip_node not in displacements:
                failures.append(f"{element}: missing centreline tip node {tip_node}")
                continue
            actual_tip = displacements[tip_node][2]
            rel_error = abs(actual_tip - expected_tip) / abs(expected_tip)
            if not math.isfinite(rel_error) or rel_error > args.relative_tolerance:
                failures.append(
                    f"{element}: tip U3={actual_tip:.8g}, beam reference={expected_tip:.8g}, "
                    f"relative error={rel_error:.3%}"
                )
            else:
                print(
                    f"PASS {element} {args.nx}x{args.ny}: tip U3={actual_tip:.8g}, "
                    f"beam reference={expected_tip:.8g}, relative error={rel_error:.3%}"
                )

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
