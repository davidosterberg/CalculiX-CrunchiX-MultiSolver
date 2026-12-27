#!/usr/bin/env python3
"""Check S4 MITC finite-strain equilibrium and a thin pressure-plate ramp."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


def last_table(text: str, label: str) -> tuple[float, dict[int, list[float]]]:
    tables = list(re.finditer(rf"{label}[^\n]*time\s+(\S+)\s*\n", text))
    if not tables:
        raise AssertionError(f"Missing {label} table")
    rows = {}
    for line in text[tables[-1].end():].splitlines():
        fields = line.split()
        if fields and fields[0].isdigit():
            rows[int(fields[0])] = [float(x) for x in fields[1:]]
        elif rows:
            break
    return float(tables[-1][1]), rows


def membrane_deck(recording: bool) -> str:
    # Uniform extension, with transverse contraction suppressed. StVK nominal
    # traction = lambda * E/(1-nu^2) * (lambda^2-1)/2, not linear E*strain.
    stretch = 1.1
    force = 0.1 * stretch * 210000 / (1 - 0.3**2) * (stretch**2 - 1) / 2
    return f"""*HEADING
S4 MITC nonlinear membrane equilibrium and RHS counting
*NODE,NSET=ALLNODES
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
*ELEMENT,TYPE=S4,ELSET=SHELL
1,1,2,3,4
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000,0.3
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS={'ON' if recording else 'OFF'}
*BOUNDARY
ALLNODES,2,6,0
1,1,1,0
4,1,1,0
*STEP,NLGEOM
*STATIC
0.1,1,1.e-8,0.1
*CLOAD
2,1,{force/2:.16g}
3,1,{force/2:.16g}
*NODE PRINT,NSET=ALLNODES
U,RF
*EL FILE,OUTPUT=2D
S
*END STEP
"""


def circular_deck() -> str:
    # The linear deflection at 2% load is over 400 plate thicknesses. A first
    # increment that large overshoots into arbitrary buckled equilibria.
    nodes = [(x, y, 0) for y in (-10, 0, 10) for x in (-10, 0, 10)]
    for r in (30, 50):
        for i in range(8):
            angle = math.radians(-135 + 45 * i)
            nodes.append((r * math.cos(angle), r * math.sin(angle), 0))
    # All normals point down: positive P gives a uniform downward load.
    quads = [(1, 4, 5, 2), (2, 5, 6, 3), (4, 7, 8, 5), (5, 8, 9, 6)]
    square = [1, 2, 3, 6, 9, 8, 7, 4]
    for inner, outer in ((square, list(range(10, 18))),
                         (list(range(10, 18)), list(range(18, 26)))):
        for i in range(8):
            j = (i + 1) % 8
            quads.append((inner[i], inner[j], outer[j], outer[i]))
    lines = ["*HEADING", "S4 MITC thin circular plate follower-pressure ramp",
             "*NODE,NSET=ALLNODES"]
    lines += [f"{i},{x:.12g},{y:.12g},{z}" for i, (x, y, z) in enumerate(nodes, 1)]
    lines += ["*NSET,NSET=RIM", ",".join(map(str, range(18, 26))),
              "*ELEMENT,TYPE=S4,ELSET=SHELL"]
    lines += [f"{i}," + ",".join(map(str, quad)) for i, quad in enumerate(quads, 1)]
    lines += ["*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC", "0.1",
              "*MATERIAL,NAME=MAT", "*ELASTIC", "210000,0.3", "*EXPERIMENTAL",
              "NONLINEAR_DIAGNOSTICS=ON", "*STEP,NLGEOM", "*STATIC",
              "0.0002,1,1.e-8,0.02", "*BOUNDARY", "RIM,1,6,0", "*DLOAD",
              "SHELL,P,0.42", "*NODE PRINT,NSET=ALLNODES", "U",
              "*NODE PRINT,NSET=RIM", "RF", "*EL FILE,OUTPUT=2D", "S", "*END STEP"]
    return "\n".join(lines) + "\n"


def rim_pressure_force(deck: str, u: dict[int, list[float]]) -> float:
    """Integrate the pressure applied directly to constrained rim DOFs.

    CalculiX's printed shell RF table contains assembled internal nodal
    forces; subtract the distributed applied force at supports to obtain
    the net support reaction.
    """
    nodes = {}
    quads = []
    mode = ""
    for line in deck.splitlines():
        if line.startswith("*"):
            mode = line
        elif mode.startswith("*NODE,"):
            fields = line.split(",")
            node = int(fields[0])
            nodes[node] = [float(x) + du for x, du in zip(fields[1:], u[node])]
        elif mode.startswith("*ELEMENT,"):
            quads.append(list(map(int, line.split(",")[1:])))
    force = 0.0
    for quad in quads:
        for r in (-1 / math.sqrt(3), 1 / math.sqrt(3)):
            for s in (-1 / math.sqrt(3), 1 / math.sqrt(3)):
                shape = [(1-r)*(1-s)/4, (1+r)*(1-s)/4,
                         (1+r)*(1+s)/4, (1-r)*(1+s)/4]
                dr = [-(1-s)/4, (1-s)/4, (1+s)/4, -(1+s)/4]
                ds = [-(1-r)/4, -(1+r)/4, (1+r)/4, (1-r)/4]
                xr = [sum(dr[i] * nodes[node][c] for i, node in enumerate(quad))
                      for c in range(2)]
                xs = [sum(ds[i] * nodes[node][c] for i, node in enumerate(quad))
                      for c in range(2)]
                area_z = xr[0] * xs[1] - xr[1] * xs[0]
                force += 0.42 * area_z * sum(shape[i] for i, node in enumerate(quad)
                                            if node >= 18)
    return force


def run(exe: Path, work: Path, job: str, deck: str) -> tuple[str, str]:
    (work / f"{job}.inp").write_text(deck)
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    result = subprocess.run([str(exe), job], cwd=work, env=env,
                            capture_output=True, text=True, timeout=180)
    (work / f"{job}.console.log").write_text(result.stdout + result.stderr)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{job} failed: {result.stdout[-3000:]} {result.stderr}")
    sta = (work / f"{job}.sta").read_text()
    rows = [line.split() for line in sta.splitlines() if re.match(r"\s*1\s+\d+", line)]
    if not rows or rows[-1][2].endswith("U") or abs(float(rows[-1][5]) - 1) > 1e-8:
        raise AssertionError(f"{job} did not complete its input step")
    diag = work / f"{job}.nldiag.jsonl"
    if "NONLINEAR_DIAGNOSTICS=ON" in deck:
        records = [json.loads(line) for line in diag.read_text().splitlines()]
        iterations = [r for r in records if r["event"] == "iteration"]
        if not iterations or max(r["increment"] for r in iterations) != int(rows[-1][1]):
            raise AssertionError(f"{job}: diagnostics increment context mismatch")
        cvg = (work / f"{job}.cvg").read_text()
        contexts = {tuple(map(int, row.split()[:4])) for row in cvg.splitlines()
                    if re.match(r"\s*1\s+\d+\s+\d+\s+\d+", row)}
        for r in iterations:
            ctx = tuple(r[k] for k in ("step", "increment", "attempt", "newton_iteration"))
            if ctx not in contexts:
                raise AssertionError(f"{job}: JSONL iteration absent from CVG: {ctx}")
    elif diag.exists():
        raise AssertionError("Recording disabled but JSONL was created")
    return (work / f"{job}.dat").read_text(), sta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="Retain decks/results in a new directory")
    args = parser.parse_args()
    exe = args.ccx.resolve()
    temporary = None
    if args.work_dir:
        work = args.work_dir.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        approved_temp = Path(os.environ.get("LOCALAPPDATA", "")) / "Temp" / "opencode"
        temporary = tempfile.TemporaryDirectory(prefix="ccx-mitc4p-equilibrium-",
            dir=approved_temp if approved_temp.is_dir() else None)
        work = Path(temporary.name)
    try:
        (work / "solver.json").write_text(json.dumps({"executable": str(exe),
            "sha256": hashlib.sha256(exe.read_bytes()).hexdigest()}, indent=2))
        displacements = []
        for enabled in (True, False):
            dat, _ = run(exe, work, f"extension_{'on' if enabled else 'off'}",
                         membrane_deck(enabled))
            _, u = last_table(dat, "displacements")
            for node in (2, 3):
                if abs(u[node][0] - 0.1) > 2e-6:
                    raise AssertionError(f"Finite-strain nominal traction mismatch: {u}")
            displacements.append(u)
        if displacements[0] != displacements[1]:
            raise AssertionError("Recording changed the numerical response")
        print("PASS S4 finite-strain StVK equilibrium; no internal force in external RHS")
        print("PASS diagnostics enabled/disabled produce identical displacement tables")
        deck = circular_deck()
        dat, _ = run(exe, work, "circular_pressure", deck)
        _, u = last_table(dat, "displacements")
        _, rf = last_table(dat, "forces")
        reaction = sum(row[2] for row in rf.values()) - rim_pressure_force(deck, u)
        expected = 0.42 * 4 * 50**2 * math.sin(math.pi / 4)
        if abs(reaction - expected) > 0.002 * expected:
            raise AssertionError(f"Pressure/reaction imbalance: {reaction} vs {expected}")
        if not -6 < u[5][2] < -1:
            raise AssertionError(f"Missing geometric stiffening: center U3={u[5][2]}")
        print(f"PASS full pressure ramp, center U3={u[5][2]:.7g} mm, "
              f"rim RF3={reaction:.7g} N")
        print("Coarse-mesh response bound is a regression guard, not analytical validation.")
    finally:
        if temporary:
            temporary.cleanup()


if __name__ == "__main__":
    main()
