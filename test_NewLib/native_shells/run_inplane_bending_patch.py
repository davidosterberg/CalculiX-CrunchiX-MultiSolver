#!/usr/bin/env python3
"""Check a piecewise-linear pure in-plane bending patch for US3, US45, and S4."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


ELEMENTS = ("US3", "US45", "S4")
NELEM_X = 4
NELEM_Y = 1
LENGTH = 4.0
HEIGHT = 1.0
THICKNESS = 0.1
YOUNGS_MODULUS = 210000.0
POISSON = 0.3
CURVATURE = 1.e-4
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$")


def nodes() -> list[tuple[float, float]]:
    xs = [LENGTH * i / NELEM_X for i in range(NELEM_X + 1)]
    ys = [HEIGHT * j / NELEM_Y for j in range(NELEM_Y + 1)]
    return [(x, y) for y in ys for x in xs]


def connectivities(element: str) -> list[tuple[int, ...]]:
    row_width = NELEM_X + 1
    quads = []
    for j in range(NELEM_Y):
        for i in range(NELEM_X):
            bl = j * row_width + i
            quads.append((bl, bl + 1, bl + row_width + 1, bl + row_width))
    if element != "US3":
        return [tuple(n + 1 for n in quad) for quad in quads]
    tris = []
    for bl, br, tr, tl in quads:
        tris.extend(((bl + 1, br + 1, tr + 1), (bl + 1, tr + 1, tl + 1)))
    return tris


def make_deck(element: str) -> str:
    xy = nodes()
    node_text = "".join(f"{i},{x:.12g},{y:.12g},0.\n" for i, (x, y) in enumerate(xy, 1))
    elems = connectivities(element)
    conn_text = f"*ELEMENT,TYPE={element},ELSET=SHELL\n" + "".join(
        f"{i},{','.join(str(node) for node in conn)}\n" for i, conn in enumerate(elems, 1)
    )
    if element == "US3":
        section = (
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n"
        )
    elif element == "US45":
        section = (
            "*USER ELEMENT,TYPE=US45,NODES=4,INTEGRATION POINTS=12,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n"
        )
    else:
        section = "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT\n"
    bcs = []
    for node, (x, _) in enumerate(xy, 1):
        ux = 0.5 * CURVATURE * (x - LENGTH / 2.0) ** 2
        bcs.extend((f"{node},1,1,{ux:.12g}\n", f"{node},2,6,0.\n"))
    return (
        f"*HEADING\n{element} pure in-plane bending patch\n*NODE,NSET=ALLNODES\n"
        + node_text + conn_text + section + f"{THICKNESS:g}\n"
        + "*MATERIAL,NAME=MAT\n*ELASTIC\n210000.,0.3\n"
        + "*STEP\n*STATIC\n1.,1.,1.e-6,1.\n*BOUNDARY\n"
        + "".join(bcs) + "*NODE PRINT,NSET=ALLNODES\nRF\n*END STEP\n"
    )


def shape_gradients_triangle(points: list[tuple[float, float]]) -> tuple[float, list[tuple[float, float]]]:
    (x1, y1), (x2, y2), (x3, y3) = points
    det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = abs(det) / 2.0
    gradients = [
        ((y2 - y3) / det, (x3 - x2) / det),
        ((y3 - y1) / det, (x1 - x3) / det),
        ((y1 - y2) / det, (x2 - x1) / det),
    ]
    return area, gradients


def analytical_reactions(element: str) -> tuple[dict[int, tuple[float, float, float]], float, float]:
    xy = nodes()
    conn = connectivities(element)
    reactions = {node: [0.0, 0.0, 0.0] for node in range(1, len(xy) + 1)}
    d11 = YOUNGS_MODULUS / (1.0 - POISSON**2)
    integrated_force_x = 0.0
    integrated_moment = 0.0
    for nodeset in conn:
        points = [xy[node - 1] for node in nodeset]
        xmid = sum(point[0] for point in points) / len(points)
        if element == "US3":
            area, gradients = shape_gradients_triangle(points)
            nodal_ux = [0.5 * CURVATURE * (point[0] - LENGTH / 2.0) ** 2 for point in points]
            eps_x = sum(ux * grad[0] for ux, grad in zip(nodal_ux, gradients))
            sigma_x = d11 * eps_x
            sigma_y = POISSON * sigma_x
            for node, (dndx, dndy) in zip(nodeset, gradients):
                reactions[node][0] += sigma_x * dndx * area * THICKNESS
                reactions[node][1] += sigma_y * dndy * area * THICKNESS
        else:
            width = max(point[0] for point in points) - min(point[0] for point in points)
            height = max(point[1] for point in points) - min(point[1] for point in points)
            area = width * height
            eps_x = CURVATURE * (xmid - LENGTH / 2.0)
            sigma_x = d11 * eps_x
            sigma_y = POISSON * sigma_x
            half_fx = sigma_x * height * THICKNESS / 2.0
            half_fy = sigma_y * width * THICKNESS / 2.0
            # Connectivity is [bottom-left, bottom-right, top-right, top-left].
            for index, node in enumerate(nodeset):
                reactions[node][0] += (-half_fx if index in (0, 3) else half_fx)
                reactions[node][1] += (-half_fy if index in (0, 1) else half_fy)
        integrated_force_x += sigma_x * area * THICKNESS
        integrated_moment += sigma_x * area * THICKNESS * (xmid - LENGTH / 2.0)
    return {node: tuple(value) for node, value in reactions.items()}, integrated_force_x, integrated_moment


def result_rows(text: str) -> dict[int, tuple[float, float, float]]:
    lines = text.splitlines()
    start = next((i + 1 for i, line in enumerate(lines) if "forces (" in line), None)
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
    global NELEM_X, NELEM_Y
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument(
        "--relative-tolerance", type=float, default=5.e-4,
        help="maximum nodal-force error relative to the largest reference component",
    )
    parser.add_argument("--nx", type=int, default=NELEM_X, help="elements along the strip")
    parser.add_argument("--ny", type=int, default=NELEM_Y, help="elements across the strip")
    parser.add_argument("--elements", nargs="+", choices=ELEMENTS, default=ELEMENTS)
    args = parser.parse_args()
    if args.nx < 1 or args.ny < 1:
        parser.error("--nx and --ny must be positive")
    NELEM_X, NELEM_Y = args.nx, args.ny
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")
    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-inplane-bending-") as temp:
        work = Path(temp)
        for element in args.elements:
            case = f"{element.lower()}_inplane_bending"
            (work / f"{case}.inp").write_text(make_deck(element))
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            dat = work / f"{case}.dat"
            if result.returncode != 0 or "Job finished" not in result.stdout or not dat.is_file():
                failures.append(f"{element}: solver failed (exit {result.returncode})")
                continue
            actual = result_rows(dat.read_text(errors="replace"))
            expected, force, moment = analytical_reactions(element)
            if actual.keys() != expected.keys():
                failures.append(f"{element}: missing reaction nodes")
                continue
            error = max(
                abs(actual[node][component] - expected[node][component])
                for node in expected
                for component in range(3)
            )
            reference_scale = max(
                abs(value) for row in expected.values() for value in row
            )
            if abs(force) > 1.e-10 or moment <= 0.0:
                failures.append(f"{element}: analytical bending resultant balance is inconsistent")
            elif not math.isfinite(error) or error > args.relative_tolerance * reference_scale:
                failures.append(
                    f"{element}: maximum nodal-force error {error:.6g} "
                    f"({error / reference_scale:.3%} of reference scale)"
                )
            else:
                print(
                    f"PASS {element}: bending reactions match element-integrated analytical stress "
                    f"(relative error {error / reference_scale:.3%})"
                )
    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
