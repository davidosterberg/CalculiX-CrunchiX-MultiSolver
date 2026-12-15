#!/usr/bin/env python3
"""Compare equivalent millimetre/MPa and metre/Pa shell-patch results."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


ELEMENTS = ("US3", "US45", "S4")
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)")


def deck(element: str, scale: float) -> str:
    xs = (0.0, scale, 2.0 * scale)
    ys = (0.0, scale)
    coords = ((xs[0], ys[0]), (xs[1], ys[0]), (xs[2], ys[0]),
              (xs[0], ys[1]), (xs[1], ys[1]), (xs[2], ys[1]))
    nodes = "".join(f"{i},{x:.12g},{y:.12g},0.\n" for i, (x, y) in enumerate(coords, 1))
    if element == "US3":
        connectivity = "*ELEMENT,TYPE=US3,ELSET=SHELL\n1,1,2,5\n2,1,5,4\n3,2,3,6\n4,2,6,5\n"
        section = (
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n"
        )
    elif element == "US45":
        connectivity = "*ELEMENT,TYPE=US45,ELSET=SHELL\n1,1,2,5,4\n2,2,3,6,5\n"
        section = (
            "*USER ELEMENT,TYPE=US45,NODES=4,INTEGRATION POINTS=12,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n"
        )
    else:
        connectivity = "*ELEMENT,TYPE=S4,ELSET=SHELL\n1,1,2,5,4\n2,2,3,6,5\n"
        section = "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT\n"
    thickness = 0.1 * scale
    u_factor = 0.001
    boundaries = []
    for node, (x, _) in enumerate(coords, 1):
        boundaries.append(f"{node},1,1,{u_factor * x:.12g}\n")
        boundaries.append(f"{node},2,6,0.\n")
    return (
        f"*HEADING\n{element} unit-invariance patch, length scale {scale:g}\n"
        "*NODE,NSET=ALLNODES\n" + nodes + connectivity + section
        + f"{thickness:.12g}\n*MATERIAL,NAME=MAT\n*ELASTIC\n{210000.0 / scale**2:.12g},0.3\n"
        + "*STEP\n*STATIC\n1.,1.,1.e-6,1.\n*BOUNDARY\n"
        + "".join(boundaries)
        + "*NODE PRINT,NSET=ALLNODES\nU,RF\n*END STEP\n"
    )


def blocks(text: str, heading: str, components: int) -> dict[int, tuple[float, ...]]:
    lines = text.splitlines()
    start = next((index + 1 for index, line in enumerate(lines) if heading in line), None)
    if start is None:
        raise AssertionError(f"missing {heading} output")
    found = {}
    for line in lines[start:]:
        match = ROW.match(line)
        if match:
            values = tuple(float(value) for value in match.groups()[1:])
            found[int(match.group(1))] = values[:components]
        elif found:
            break
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--relative-tolerance", type=float, default=2.e-6)
    parser.add_argument("--absolute-force-tolerance", type=float, default=2.e-5)
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-unit-invariance-") as temp:
        work = Path(temp)
        for element in ELEMENTS:
            results = {}
            for label, scale in (("mm", 1.0), ("m", 0.001)):
                case = f"{element.lower()}_{label}"
                (work / f"{case}.inp").write_text(deck(element, scale))
                run = subprocess.run(
                    [str(executable), case], cwd=work, capture_output=True, text=True, check=False
                )
                dat = work / f"{case}.dat"
                if run.returncode != 0 or "Job finished" not in run.stdout or not dat.is_file():
                    failures.append(f"{case}: solver failed (exit {run.returncode})")
                    continue
                text = dat.read_text(errors="replace")
                results[label] = (
                    blocks(text, "displacements (", 3),
                    blocks(text, "forces (", 3),
                )
            if len(results) != 2:
                continue
            mm_u, mm_rf = results["mm"]
            m_u, m_rf = results["m"]
            if mm_u.keys() != m_u.keys() or mm_rf.keys() != m_rf.keys():
                failures.append(f"{element}: node sets differ between unit systems")
                continue
            errors = []
            for node in mm_u:
                errors.extend(abs(mm_u[node][i] - m_u[node][i] / 0.001) for i in range(3))
            for node in mm_rf:
                errors.extend(abs(mm_rf[node][i] - m_rf[node][i]) for i in range(3))
            max_error = max(errors, default=0.0)
            scale_value = max(
                [abs(value) for row in mm_u.values() for value in row]
                + [abs(value) for row in mm_rf.values() for value in row]
                + [1.0]
            )
            if not math.isfinite(max_error) or max_error > max(
                args.absolute_force_tolerance, args.relative_tolerance * scale_value
            ):
                failures.append(f"{element}: converted response mismatch {max_error:.6g}")
            else:
                print(f"PASS {element}: converted displacements and forces are unit-invariant")

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
