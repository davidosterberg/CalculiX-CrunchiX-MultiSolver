#!/usr/bin/env python3
"""Compare a small assembled US3 transverse modal patch across penalty factors."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


FREQUENCY_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
)
NODE_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
    r"\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$"
)


def deck(cell: float, thickness: float, penalty: float, mode_count: int) -> str:
    nx = ny = 2
    coords = [
        (cell * i, cell * j)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    lines = ["*HEADING", "US3 2x2 transverse modal patch", "*NODE,NSET=ALLNODES"]
    lines.extend(f"{node},{x:.12g},{y:.12g},0." for node, (x, y) in enumerate(coords, 1))
    triangles = []
    for j in range(ny):
        for i in range(nx):
            bl = j * (nx + 1) + i
            br, tl, tr = bl + 1, bl + nx + 1, bl + nx + 2
            triangles.extend(((bl, br, tr), (bl, tr, tl)))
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
            "*BOUNDARY",
        ]
    )
    for node, (x, _) in enumerate(coords, 1):
        # Suppress in-plane motion/drilling; clamp the left edge in transverse
        # translation and rotations, leaving only the w/R1/R2 modal subsystem.
        lines.extend([f"{node},1,2,0.", f"{node},6,6,0."])
        if x == 0.0:
            lines.append(f"{node},3,5,0.")
    lines.extend(
        [
            "*STEP",
            "*FREQUENCY",
            str(mode_count),
            "*NODE PRINT,NSET=ALLNODES",
            "U",
            "*END STEP",
        ]
    )
    return "\n".join(lines) + "\n"


def parse_modes(dat: str, mode_count: int, cell: float):
    start = dat.find("E I G E N V A L U E   O U T P U T")
    end = dat.find("P A R T I C I P A T I O N", start)
    if start < 0 or end < 0:
        raise RuntimeError("frequency table missing")
    frequencies = {}
    for line in dat[start:end].splitlines():
        match = FREQUENCY_ROW.match(line)
        if match:
            frequencies[int(match.group(1))] = float(match.group(4))
    mode_shapes = {}
    for mode in range(1, mode_count + 1):
        marker = re.search(
            rf"E I G E N V A L U E\s+N U M B E R\s+{mode}(?!\d)",
            dat[end:],
        )
        if marker is None:
            break
        position = end + marker.start()
        displacement_marker = "displacements (v(i),i=1..ndof)"
        position = dat.find(displacement_marker, position)
        if position < 0:
            break
        values = {}
        for line in dat[position:].splitlines()[1:]:
            match = NODE_ROW.match(line)
            if match:
                values[int(match.group(1))] = [float(match.group(i)) for i in range(2, 8)]
            elif values:
                break
        if len(values) != 9:
            break
        # Compare transverse translations and length-scaled rotations together.
        mode_shapes[mode] = [
            component
            for node in range(1, 10)
            for component in (
                values[node][2], cell * values[node][3], cell * values[node][4]
            )
        ]
    if len(frequencies) != mode_count or len(mode_shapes) != mode_count:
        raise RuntimeError(
            f"requested {mode_count} modes but parsed {len(frequencies)} frequencies "
            f"and {len(mode_shapes)} mode shapes"
        )
    return frequencies, mode_shapes


def mac(left: list[float], right: list[float]) -> float:
    dot = sum(a * b for a, b in zip(left, right))
    left_norm = math.sqrt(sum(value * value for value in left))
    right_norm = math.sqrt(sum(value * value for value in right))
    return (dot * dot) / (left_norm * left_norm * right_norm * right_norm)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--cell", type=float, default=300.0,
                        help="square cell edge in model length units")
    parser.add_argument("--thickness", type=float, default=10.0)
    parser.add_argument("--modes", type=int, default=12)
    parser.add_argument("--penalties", nargs="+", type=float,
                        default=[0.0, 1.e-4, 1.e-3, 1.e-2, 0.1, 1.0])
    args = parser.parse_args()
    if not args.ccx.is_file():
        parser.error(f"CalculiX executable does not exist: {args.ccx}")
    if args.cell <= 0.0 or args.thickness <= 0.0 or args.modes < 1:
        parser.error("cell, thickness, and mode count must be positive")
    if any(value < 0.0 for value in args.penalties):
        parser.error("penalty factors must be nonnegative")
    if 0.0 not in args.penalties:
        parser.error("include penalty factor 0 as the baseline")

    results = {}
    with tempfile.TemporaryDirectory(prefix="ccx-us3-modal-patch-") as temp:
        work = Path(temp)
        for penalty in args.penalties:
            case = f"m{penalty:g}".replace(".", "p")
            (work / f"{case}.inp").write_text(
                deck(args.cell, args.thickness, penalty, args.modes)
            )
            run = subprocess.run(
                [str(args.ccx.resolve()), case], cwd=work,
                capture_output=True, text=True, check=False,
            )
            dat = work / f"{case}.dat"
            if run.returncode or "Job finished" not in run.stdout or not dat.is_file():
                print(f"FAIL penalty={penalty:g}: modal solve failed")
                print((run.stdout + run.stderr)[-1500:])
                return 1
            try:
                results[penalty] = parse_modes(
                    dat.read_text(errors="replace"), args.modes, args.cell
                )
            except RuntimeError as error:
                print(f"FAIL penalty={penalty:g}: {error}")
                return 1

    baseline_freq, baseline_shapes = results[0.0]
    print(
        f"US3 transverse modal patch: 2x2 square cells, cell={args.cell:g}, "
        f"patch={2*args.cell:g}x{2*args.cell:g}, thickness={args.thickness:g}"
    )
    print("penalty       frequencies (cycles/time), modes 1..N; same-index MAC vs zero penalty")
    for penalty in args.penalties:
        frequencies, shapes = results[penalty]
        shifts = [
            100.0 * (frequencies[mode] / baseline_freq[mode] - 1.0)
            for mode in range(1, args.modes + 1)
        ]
        macs = [mac(baseline_shapes[mode], shapes[mode]) for mode in range(1, args.modes + 1)]
        print(f"{penalty:<12g}" + " ".join(f"{frequencies[m]:.6g}" for m in range(1, args.modes + 1)))
        if penalty != 0.0:
            print("  frequency shifts (%): " + " ".join(f"{value:+.4g}" for value in shifts))
            print("  same-index MAC:       " + " ".join(f"{value:.5f}" for value in macs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
