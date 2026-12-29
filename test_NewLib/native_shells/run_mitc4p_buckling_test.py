#!/usr/bin/env python3
"""Compare native MITC4+ and expanded S4 linear plate-buckling factors."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


FACTOR_ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s*$", re.MULTILINE)


def plate_deck(*, native: bool, modes: int = 6) -> str:
    nx = ny = 20
    length = width = 1000.0
    thickness = 10.0

    def node(i: int, j: int) -> int:
        return j * (nx + 1) + i + 1

    lines = ["*HEADING", "Simply supported square plate buckling", "*NODE"]
    for j in range(ny + 1):
        for i in range(nx + 1):
            lines.append(
                f"{node(i, j)},{length*i/nx:.12g},{width*j/ny:.12g},0."
            )
    lines.append("*ELEMENT,TYPE=S4,ELSET=SHELL")
    element = 1
    for j in range(ny):
        for i in range(nx):
            lines.append(
                f"{element},{node(i,j)},{node(i+1,j)},"
                f"{node(i+1,j+1)},{node(i,j+1)}"
            )
            element += 1

    for name, ids in (
        ("XMIN", [node(0, j) for j in range(ny + 1)]),
        ("XMAX", [node(nx, j) for j in range(ny + 1)]),
        ("YMIN", [node(i, 0) for i in range(nx + 1)]),
        ("YMAX", [node(i, ny) for i in range(nx + 1)]),
        ("PIN", [node(0, 0)]),
    ):
        lines.append(f"*NSET,NSET={name}")
        lines.extend(str(label) for label in ids)

    formulation = ",FORM=MITC4+" if native else ""
    lines.extend(
        [
            f"*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT{formulation}",
            f"{thickness:g}",
            "*MATERIAL,NAME=MAT",
            "*ELASTIC",
            "210000.,0.3",
            "*DENSITY",
            "7.8e-9",
            "*STEP,NLGEOM=NO",
            "*STATIC",
            "1.,1.",
            "*BOUNDARY",
            "XMIN,1,1,0.",
            "XMAX,1,1,-0.1",
            "XMIN,3,3,0.",
            "XMAX,3,3,0.",
            "YMIN,3,3,0.",
            "YMAX,3,3,0.",
            "PIN,2,2,0.",
            "*EL FILE,OUTPUT=2D",
            "S",
            "*END STEP",
            "*STEP",
            "*BUCKLE",
            str(modes),
            "*BOUNDARY",
            "XMIN,1,1,0.",
            "XMAX,1,1,-0.1",
            "XMIN,3,3,0.",
            "XMAX,3,3,0.",
            "YMIN,3,3,0.",
            "YMAX,3,3,0.",
            "PIN,2,2,0.",
            "*EL FILE,OUTPUT=2D",
            "S",
            "*NODE FILE",
            "U",
            "*END STEP",
        ]
    )
    return "\n".join(lines) + "\n"


def run_case(ccx: Path, folder: Path, job: str, *, native: bool) -> list[float]:
    (folder / f"{job}.inp").write_text(plate_deck(native=native))
    result = subprocess.run(
        [str(ccx), job], cwd=folder, capture_output=True, text=True, check=False
    )
    if result.returncode:
        raise RuntimeError(f"{job} failed:\n{result.stdout}\n{result.stderr}")
    dat = (folder / f"{job}.dat").read_text(errors="replace")
    start = dat.find("B U C K L I N G   F A C T O R   O U T P U T")
    if start < 0:
        raise AssertionError(f"{job}: missing buckling factor table")
    factors = [float(match.group(2)) for match in FACTOR_ROW.finditer(dat[start:])]
    if len(factors) != 6 or not all(math.isfinite(value) for value in factors):
        raise AssertionError(f"{job}: expected six finite factors, got {factors}")
    return factors


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    args = parser.parse_args()
    ccx = args.ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="mitc4p-buckling-") as temp:
        folder = Path(temp)
        expanded = run_case(ccx, folder, "expanded_s4", native=False)
        native = run_case(ccx, folder, "native_mitc4p", native=True)

    ref = 3.61
    if abs(native[0] / ref - 1.0) > 0.015:
        raise AssertionError(
            f"native first factor {native[0]:.6f} is outside 1.5% of {ref:.3f}"
        )
    if abs(native[0] / expanded[0] - 1.0) > 0.02:
        raise AssertionError(
            f"native and expanded S4 first factors differ by more than 2%: "
            f"{native[0]:.6f} vs {expanded[0]:.6f}"
        )
    print(
        "PASS MITC4+ square-plate buckling: "
        f"first factor {native[0]:.6f} (reference {ref:.3f}); "
        f"expanded S4 {expanded[0]:.6f}; six finite modes returned"
    )


if __name__ == "__main__":
    main()
