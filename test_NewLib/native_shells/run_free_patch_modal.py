#!/usr/bin/env python3
"""Probe a completely free US3 patch while tracking its rigid-body modes.

This deliberately requests only the first nine modes: on the current Windows
build, larger requests have intermittently crashed for the fully free US3
model, despite the requested modes being present in the .dat file.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import tempfile
from pathlib import Path


FREQUENCY_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
)


def make_deck(cell: float, thickness: float, penalty: float, modes: int) -> str:
    coords = [(cell * i, cell * j) for j in range(3) for i in range(3)]
    triangles = []
    for j in range(2):
        for i in range(2):
            bl = j * 3 + i
            triangles.extend(((bl, bl + 1, bl + 4), (bl, bl + 4, bl + 3)))
    lines = ["*HEADING", "Completely free 2x2 US3 patch", "*NODE,NSET=ALLNODES"]
    lines.extend(f"{node},{x:.12g},{y:.12g},0." for node, (x, y) in enumerate(coords, 1))
    lines.extend(["*ELEMENT,TYPE=US3,ELSET=SHELL"])
    lines.extend(
        f"{eid},{a + 1},{b + 1},{c + 1}"
        for eid, (a, b, c) in enumerate(triangles, 1)
    )
    lines.extend(
        [
            "*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS=3,MAXDOF=6",
            "*USER SECTION,ELSET=SHELL,MATERIAL=MAT,CONSTANTS=2",
            f"{thickness:.12g},{penalty:.12g}",
            "*MATERIAL,NAME=MAT",
            "*ELASTIC",
            "210000.,0.3",
            "*DENSITY",
            "7.8e-9",
            "*STEP",
            "*FREQUENCY",
            str(modes),
            "*END STEP",
        ]
    )
    return "\n".join(lines) + "\n"


def read_frequencies(dat: str) -> list[float]:
    start = dat.find("E I G E N V A L U E   O U T P U T")
    end = dat.find("P A R T I C I P A T I O N", start)
    if start < 0 or end < 0:
        raise RuntimeError("frequency table missing")
    result = []
    for line in dat[start:end].splitlines():
        match = FREQUENCY_ROW.match(line)
        if match:
            result.append(float(match.group(4)))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--cell", type=float, default=300.0)
    parser.add_argument("--thickness", type=float, default=10.0)
    parser.add_argument("--modes", type=int, default=9,
                        help="request at most 9 modes for this diagnostic")
    parser.add_argument("--penalties", nargs="+", type=float, default=[0.0, 1.e-3])
    args = parser.parse_args()
    if not args.ccx.is_file():
        parser.error(f"CalculiX executable does not exist: {args.ccx}")
    if args.cell <= 0.0 or args.thickness <= 0.0 or not 1 <= args.modes <= 9:
        parser.error("cell/thickness must be positive and mode count must be 1..9")
    if any(value < 0.0 for value in args.penalties):
        parser.error("penalty factors must be nonnegative")

    with tempfile.TemporaryDirectory(prefix="ccx-us3-free-modal-") as temp:
        work = Path(temp)
        for penalty in args.penalties:
            job = f"free_{penalty:g}".replace(".", "p")
            (work / f"{job}.inp").write_text(
                make_deck(args.cell, args.thickness, penalty, args.modes)
            )
            run = subprocess.run(
                [str(args.ccx.resolve()), job], cwd=work,
                capture_output=True, text=True, check=False,
            )
            dat = work / f"{job}.dat"
            if run.returncode or "Job finished" not in run.stdout or not dat.is_file():
                print(f"FAIL penalty={penalty:g}: exit={run.returncode}; solver did not finish")
                print((run.stdout + run.stderr)[-1500:])
                return 1
            try:
                frequencies = read_frequencies(dat.read_text(errors="replace"))
            except RuntimeError as error:
                print(f"FAIL penalty={penalty:g}: {error}")
                return 1
            if len(frequencies) != args.modes:
                print(f"FAIL penalty={penalty:g}: parsed {len(frequencies)} of {args.modes} modes")
                return 1
            # A free, stable shell patch has six rigid-body modes. Numerical
            # roundoff can make some of their reported frequencies nonzero.
            rigid = sum(abs(value) < 1.e-3 for value in frequencies)
            if rigid < min(6, args.modes):
                print(f"WARN penalty={penalty:g}: only {rigid} near-zero modes detected")
            print(
                f"penalty={penalty:g}: cycles/time="
                + ", ".join(f"{value:.8g}" for value in frequencies)
                + f"; near-zero (<1e-3) modes={rigid}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
