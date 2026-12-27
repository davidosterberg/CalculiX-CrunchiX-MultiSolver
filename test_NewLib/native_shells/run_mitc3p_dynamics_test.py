#!/usr/bin/env python3
"""Exercise MITC3+ modal, prestressed-modal, buckling, and Coriolis paths."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)")
DISPLACEMENT_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
    r"\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$",
    re.MULTILINE,
)
FACTOR = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s*$", re.MULTILINE)
FORCE_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$",
    re.MULTILINE,
)


def nodes_and_triangles(nx: int, ny: int) -> tuple[list[str], list[str]]:
    def node(i: int, j: int) -> int:
        return j * (nx + 1) + i + 1

    nodes = [
        f"{node(i, j)},{i / nx:.12g},{j / ny:.12g},0."
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    elements: list[str] = []
    eid = 1
    for j in range(ny):
        for i in range(nx):
            a, b = node(i, j), node(i + 1, j)
            c, d = node(i + 1, j + 1), node(i, j + 1)
            elements.extend((f"{eid},{a},{b},{c}", f"{eid + 1},{a},{c},{d}"))
            eid += 2
    return nodes, elements


def modal_deck(force: float = 0.0) -> str:
    nodes, elements = nodes_and_triangles(1, 1)
    lines = ["*HEADING", "MITC3+ dynamics patch", "*NODE,NSET=ALLNODES", *nodes,
             "*ELEMENT,TYPE=S3,ELSET=SHELL", *elements,
             "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC3+", "0.1",
             "*MATERIAL,NAME=MAT", "*ELASTIC", "210000.,0.3", "*DENSITY", "2.",
             "*BOUNDARY", "ALLNODES,3,6,0.", "1,1,2,0.", "2,2,2,0."]
    if force:
        lines.extend(("*STEP", "*STATIC", "1.,1.,1.e-6,1.", "*CLOAD",
                      f"2,1,{force:.12g}", "*END STEP", "*STEP,PERTURBATION"))
    else:
        lines.append("*STEP")
    lines.extend(("*FREQUENCY", "1", "*END STEP"))
    return "\n".join(lines) + "\n"


def buckling_deck() -> str:
    nx = ny = 4
    nodes, elements = nodes_and_triangles(nx, ny)

    def node(i: int, j: int) -> int:
        return j * (nx + 1) + i + 1

    sets = []
    for name, ids in (
        ("XMIN", [node(0, j) for j in range(ny + 1)]),
        ("XMAX", [node(nx, j) for j in range(ny + 1)]),
        ("YMIN", [node(i, 0) for i in range(nx + 1)]),
        ("YMAX", [node(i, ny) for i in range(nx + 1)]),
        ("PIN", [node(0, 0)]),
    ):
        sets.extend((f"*NSET,NSET={name}", ",".join(map(str, ids))))
    lines = ["*HEADING", "MITC3+ plate buckling", "*NODE", *nodes,
             "*ELEMENT,TYPE=S3,ELSET=SHELL", *elements, *sets,
             "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC3+", "0.1",
             "*MATERIAL,NAME=MAT", "*ELASTIC", "210000.,0.3", "*DENSITY", "7.8e-9",
             "*STEP", "*STATIC", "1.,1.", "*BOUNDARY", "XMIN,1,1,0.",
             "XMAX,1,1,-1.", "XMIN,3,3,0.", "XMAX,3,3,0.", "YMIN,3,3,0.",
             "YMAX,3,3,0.", "PIN,2,2,0.", "*END STEP", "*STEP", "*BUCKLE", "2",
             "*BOUNDARY", "XMIN,1,1,0.", "XMAX,1,1,-1.", "XMIN,3,3,0.",
             "XMAX,3,3,0.", "YMIN,3,3,0.", "YMAX,3,3,0.", "PIN,2,2,0.",
             "*END STEP"]
    return "\n".join(lines) + "\n"


def coriolis_deck() -> str:
    return """*HEADING
MITC3+ adaptation of the analytical US3 Coriolis rotor
*NODE,NSET=ALLNODES
1,0,0,0
2,1,0,0
3,0,1,0
*ELEMENT,TYPE=S3,ELSET=SHELL
1,1,2,3
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC3+
1.
*ELEMENT,TYPE=SPRING1,ELSET=SX
3,2
*SPRING,ELSET=SX
1
1000.
*ELEMENT,TYPE=SPRING1,ELSET=SY
4,2
*SPRING,ELSET=SY
2
1000.
*ELEMENT,TYPE=SPRING1,ELSET=SZ
5,2
*SPRING,ELSET=SZ
3
1000000.
*MATERIAL,NAME=MAT
*ELASTIC
0.0001,0.3
*DENSITY
1.
*BOUNDARY
ALLNODES,4,6,0.
1,1,3,0.
3,1,3,0.
*STEP
*STATIC
1.,1.,1.e-6,1.
*END STEP
*STEP,PERTURBATION
*FREQUENCY,STORAGE=YES
3
*END STEP
*STEP,PERTURBATION
*COMPLEX FREQUENCY,CORIOLIS
3
*DLOAD
SHELL,CENTRIF,400.,0.,0.,0.,0.,0.,1.
*END STEP
"""


def nlgeom_deck() -> str:
    nodes, elements = nodes_and_triangles(1, 1)
    return "\n".join((
        "*HEADING", "MITC3+ second-order geometric tangent smoke",
        "*NODE,NSET=ALLNODES", *nodes, "*ELEMENT,TYPE=S3,ELSET=SHELL", *elements,
        "*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC3+", "0.1",
        "*MATERIAL,NAME=MAT", "*ELASTIC", "210000.,0.3",
        "*BOUNDARY", "1,1,6,0.", "2,1,6,0.", "3,1,2,0.", "4,1,2,0.",
        "*STEP,NLGEOM=YES", "*STATIC", "1.,1.,1.e-6,1.",
        "*NODE PRINT,NSET=ALLNODES", "U,RF",
        "*CLOAD", "3,3,0.001", "*END STEP",
    )) + "\n"


def run(executable: Path, folder: Path, name: str, deck: str) -> str:
    (folder / f"{name}.inp").write_text(deck)
    result = subprocess.run([str(executable), name], cwd=folder,
                            capture_output=True, text=True, check=False)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{name} failed (exit {result.returncode})\n"
                             f"{result.stdout}\n{result.stderr}")
    return (folder / f"{name}.dat").read_text(errors="replace")


def rows_for_step(text: str, step: int) -> list[tuple[int, float, float, float]]:
    start = text.find(f"S T E P       {step}")
    table = text.find("E I G E N V A L U E   O U T P U T", start)
    if start < 0 or table < 0:
        raise AssertionError(f"step {step}: eigenvalue output missing")
    rows = []
    for line in text[table:].splitlines():
        match = ROW.match(line)
        if match:
            rows.append((int(match.group(1)), *(float(match.group(i)) for i in (2, 3, 4))))
        elif rows:
            break
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    executable = parser.parse_args().ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc3p-dynamics-") as temp:
        work = Path(temp)
        modal = rows_for_step(run(executable, work, "modal", modal_deck()), 1)
        if len(modal) != 1 or modal[0][2] <= 0.0 or not math.isfinite(modal[0][2]):
            raise AssertionError(f"ordinary modal result is invalid: {modal}")

        nlgeom_dat = run(executable, work, "second_order_tangent", nlgeom_deck())
        displacements = {
            int(match.group(1)): tuple(float(match.group(i)) for i in range(2, 8))
            for match in DISPLACEMENT_ROW.finditer(nlgeom_dat)
        }
        if (3 not in displacements or
                not all(math.isfinite(value) for value in displacements[3]) or
                displacements[3][2] <= 0.0):
            raise AssertionError(
                f"MITC3+ NLGEOM patch displacement is invalid: {displacements}"
            )
        force_start = nlgeom_dat.find("forces (fx,fy,fz)")
        force_rows = (
            FORCE_ROW.findall(nlgeom_dat[force_start:]) if force_start >= 0 else []
        )
        node1_rf = next((row for row in force_rows if int(row[0]) == 1), None)
        # At this load the response is linear: the linear step is the reference.
        linear_dat = run(executable, work, "nlgeom_linear",
                         nlgeom_deck().replace(",NLGEOM=YES", ""))
        linear_rf = next(row for row in FORCE_ROW.findall(
            linear_dat[linear_dat.index("forces (fx,fy,fz)"):]) if int(row[0]) == 1)
        if node1_rf is None or not math.isclose(
            float(node1_rf[3]), float(linear_rf[3]), rel_tol=2.0e-5, abs_tol=1.0e-8
        ):
            raise AssertionError(
                "nonlinear MITC3+ RF recovery did not use the converged element state: "
                f"{node1_rf}"
            )

        base = rows_for_step(run(executable, work, "prestress_base", modal_deck()), 1)
        loaded = rows_for_step(
            run(executable, work, "prestress_loaded", modal_deck(force=10000.0)), 2
        )
        if not base or not loaded or loaded[0][2] <= base[0][2] * 1.001:
            raise AssertionError(f"tensile preload did not stiffen the mode: {base}, {loaded}")

        buckle_dat = run(executable, work, "buckling", buckling_deck())
        start = buckle_dat.find("B U C K L I N G   F A C T O R   O U T P U T")
        factors = [float(m.group(2)) for m in FACTOR.finditer(buckle_dat[start:])]
        if start < 0 or len(factors) < 2 or not all(math.isfinite(x) and x > 0.0 for x in factors[:2]):
            raise AssertionError(f"buckling factors are invalid: {factors}")

        corio_dat = run(executable, work, "coriolis", coriolis_deck())
        unspun = rows_for_step(corio_dat, 2)
        spun = rows_for_step(corio_dat, 3)
        values = [row[1] for row in spun]
        area, density, thickness = 0.5, 1.0, 1.0
        nodal_mass = density * thickness * area / 6.0
        spring_stiffness, spin_speed = 1000.0, 20.0
        zero_spin_frequency = math.sqrt(spring_stiffness / nodal_mass)
        center = math.sqrt(zero_spin_frequency ** 2 + spin_speed ** 2)
        expected = [center - spin_speed, center + spin_speed]
        errors = [abs(actual - target) / target
                  for actual, target in zip(values, expected)]
        if len(unspun) != 2 or len(values) != 2 or max(errors) > 2.e-5:
            raise AssertionError(
                "MITC3+ analytical whirl split differs from the US3 result: "
                f"unspun={unspun}, calculated={values}, expected={expected} rad/time"
            )

    print("PASS MITC3+ ordinary and prestressed modal analyses")
    print("PASS MITC3+ NLGEOM second-order tangent path")
    print(f"PASS MITC3+ nonlinear RF recovery: node 1 Fz={float(node1_rf[3]):.6g}")
    print(f"PASS MITC3+ linear buckling: factors {factors[:2]}")
    print(f"PASS MITC3+ analytical Coriolis whirl split: {values[0]:.6g}, "
          f"{values[1]:.6g} rad/time; expected {expected[0]:.6g}, "
          f"{expected[1]:.6g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
