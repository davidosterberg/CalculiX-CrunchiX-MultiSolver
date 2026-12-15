#!/usr/bin/env python3
"""Check constant-strain patch reactions across shell-element aspect ratios."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ELEMENTS = ("US3", "US45", "S4")
ASPECT_RATIOS = (1.0, 2.0, 4.0)
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$")


def deck(element: str, ratio: float) -> str:
    nodes = (
        f"1, 0., 0., 0.\n2, {ratio / 2:.12g}, 0., 0.\n3, {ratio:.12g}, 0., 0.\n"
        f"4, 0., 1., 0.\n5, {ratio / 2:.12g}, 1., 0.\n6, {ratio:.12g}, 1., 0.\n"
    )
    if element == "US3":
        connectivity = "*ELEMENT,TYPE=US3,ELSET=SHELL\n1,1,2,5\n2,1,5,4\n3,2,3,6\n4,2,6,5\n"
        section = (
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n0.1\n"
        )
    elif element == "US45":
        connectivity = "*ELEMENT,TYPE=US45,ELSET=SHELL\n1,1,2,5,4\n2,2,3,6,5\n"
        section = (
            "*USER ELEMENT,TYPE=US45,NODES=4,INTEGRATION POINTS=12,MAXDOF=6\n"
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=1\n0.1\n"
        )
    else:
        connectivity = "*ELEMENT,TYPE=S4,ELSET=SHELL\n1,1,2,5,4\n2,2,3,6,5\n"
        section = "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT\n0.1\n"

    boundaries = []
    for node, x in enumerate((0.0, ratio / 2, ratio, 0.0, ratio / 2, ratio), 1):
        boundaries.append(f"{node},1,1,{0.001 * x:.12g}\n")
        boundaries.append(f"{node},2,6,0.\n")
    return (
        f"*HEADING\n{element} aspect-ratio {ratio:g} membrane patch\n"
        "*NODE,NSET=ALLNODES\n" + nodes + connectivity + section
        + "*MATERIAL,NAME=MAT\n*ELASTIC\n210000.,0.3\n"
        + "*STEP\n*STATIC\n1.,1.,1.e-6,1.\n*BOUNDARY\n"
        + "".join(boundaries)
        + "*NODE PRINT,NSET=ALLNODES\nRF\n*END STEP\n"
    )


def force_rows(text: str) -> dict[int, tuple[float, float, float]]:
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


def expected_reactions(ratio: float) -> dict[int, tuple[float, float, float]]:
    e, nu, thickness, strain = 210000.0, 0.3, 0.1, 0.001
    sigma_x = e * strain / (1.0 - nu * nu)
    sigma_y = nu * sigma_x
    end_x = sigma_x * thickness / 2.0
    end_y = sigma_y * thickness * ratio / 4.0
    mid_y = 2.0 * end_y
    return {
        1: (-end_x, -end_y, 0.0),
        2: (0.0, -mid_y, 0.0),
        3: (end_x, -end_y, 0.0),
        4: (-end_x, end_y, 0.0),
        5: (0.0, mid_y, 0.0),
        6: (end_x, end_y, 0.0),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--tolerance", type=float, default=3.e-5)
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-aspect-ratio-") as temp:
        work = Path(temp)
        for element in ELEMENTS:
            errors = []
            for ratio in ASPECT_RATIOS:
                case = f"{element.lower()}_ar{ratio:g}".replace(".", "p")
                (work / f"{case}.inp").write_text(deck(element, ratio))
                result = subprocess.run(
                    [str(executable), case], cwd=work, capture_output=True, text=True, check=False
                )
                if result.returncode != 0 or "Job finished" not in result.stdout:
                    failures.append(f"{case}: solver failed (exit {result.returncode})")
                    continue
                dat = work / f"{case}.dat"
                actual = force_rows(dat.read_text(errors="replace")) if dat.is_file() else {}
                expected = expected_reactions(ratio)
                if actual.keys() != expected.keys():
                    failures.append(f"{case}: reaction output missing nodes")
                    continue
                error = max(
                    abs(actual[node][component] - expected[node][component])
                    for node in expected
                    for component in range(3)
                )
                if not math.isfinite(error):
                    failures.append(f"{case}: non-finite reaction error")
                else:
                    errors.append(error)
            if len(errors) == len(ASPECT_RATIOS) and max(errors) <= args.tolerance:
                print(f"PASS {element}: analytical reaction error <= {max(errors):.3g} over AR 1, 2, 4")
            elif len(errors) == len(ASPECT_RATIOS):
                failures.append(
                    f"{element}: maximum analytical reaction error {max(errors):.6g} "
                    f"over aspect-ratio sweep"
                )

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
