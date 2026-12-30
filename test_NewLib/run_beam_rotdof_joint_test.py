#!/usr/bin/env python3
"""Expanded beams sharing a node with elements with genuine rotational DOFs.

A B32/B31 node shared with a UBUSH or a native MITC4+ shell gets a knot whose
rotations are exposed on the node's DOFs 4-6 (gen3drotmpc). Checks:

1. linear: the joint gives the same tip response as a standard CalculiX knot
   (section-change stub, loads at the beam node), for axial, shear, bending
   and torque; the beam node reports the rotation of the attached element;
   a native MITC4+ shell transfers the same moments as a UBUSH;
2. NLGEOM: a free beam hanging from a UBUSH follows a 1 rad rigid rotation of
   the far UBUSH node exactly, without reaction forces;
3. a prescribed rotation reaches an MPC-dependent rotational DOF through an
   element (resultsforc used to skip dependent DOFs above 3);
4. linear: a free beam follows a small prescribed rotation of the UBUSH node.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

MATERIAL = "*MATERIAL,NAME=STEEL\n*ELASTIC\n210000.,0.3\n"

BEAMS = {
    "B32": ("*ELEMENT,TYPE=B32,ELSET=EB\n1,1,2,3\n",
            "*BEAM SECTION,ELSET=EB,MATERIAL=STEEL,SECTION=CIRC\n10.,10.\n0.,1.,0.\n",
            "*ELEMENT,TYPE=B32,ELSET=STUB\n2,3,8,9\n",
            "*BEAM SECTION,ELSET=STUB,MATERIAL=STEEL,SECTION=CIRC\n4.,4.\n0.,1.,0.\n"),
    "B31": ("*ELEMENT,TYPE=B31,ELSET=EB\n1,1,2\n2,2,3\n",
            "*BEAM SECTION,ELSET=EB,MATERIAL=STEEL,SECTION=RECT\n10.,10.\n0.,1.,0.\n",
            "*ELEMENT,TYPE=B31,ELSET=STUB\n3,3,9\n",
            "*BEAM SECTION,ELSET=STUB,MATERIAL=STEEL,SECTION=RECT\n4.,4.\n0.,1.,0.\n"),
}

NODES = "*NODE\n1,0.,0.,0.\n2,50.,0.,0.\n3,100.,0.,0.\n"
UBUSH = ("*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6\n"
         "*ELEMENT,TYPE=UBUSH,ELSET=BUSH\n10,3,4\n*USER SECTION,ELSET=BUSH,CONSTANTS=6\n")
LOADS = [(1, 1000.), (3, 100.), (5, 1.e4), (4, 1.e4)]


def steps(loads, printset):
    out = []
    for nodes, dof, val in loads:
        cards = "".join(f"{n},{dof},{val / len(nodes)}\n" for n in nodes)
        out.append(f"*STEP\n*STATIC\n*CLOAD,OP=NEW\n{cards}"
                   f"*NODE PRINT,NSET={printset}\nU\n*END STEP\n")
    return "".join(out)


def knot_reference(kind):
    elem, sect, stub, ssec = BEAMS[kind]
    return (f"*HEADING\n{kind} standard knot reference\n{NODES}"
            "8,100.5,0.,0.\n9,101.,0.,0.\n"
            f"{elem}{stub}{MATERIAL}{sect}{ssec}*NSET,NSET=PR\n3\n*BOUNDARY\n1,1,6\n"
            + steps([([3], d, v) for d, v in LOADS], "PR"))


def ubush_joint(kind):
    elem, sect, _, _ = BEAMS[kind]
    return (f"*HEADING\n{kind} tip shared with a UBUSH\n{NODES}4,100.,0.,0.\n"
            f"{elem}{UBUSH}1.e12,1.e12,1.e12,1.e14,1.e14,1.e14\n{MATERIAL}{sect}"
            "*NSET,NSET=PR\n3,4\n*BOUNDARY\n1,1,6\n"
            + steps([([4], d, v) for d, v in LOADS], "PR"))


def shell_joint(kind):
    elem, sect, _, _ = BEAMS[kind]
    return (f"*HEADING\n{kind} tip shared with a native MITC4+ shell\n{NODES}"
            "5,110.,0.,0.\n6,110.,10.,0.\n7,100.,10.,0.\n"
            f"{elem}*ELEMENT,TYPE=S4,ELSET=PLATE\n20,3,5,6,7\n{MATERIAL}"
            "*MATERIAL,NAME=STIFF\n*ELASTIC\n2.1e9,0.3\n"
            f"{sect}*SHELL SECTION,ELSET=PLATE,MATERIAL=STIFF,FORM=MITC4+\n5.\n"
            "*NSET,NSET=PR\n3,5,6\n*BOUNDARY\n1,1,6\n"
            + steps([([5, 6], d, v) for d, v in LOADS if d in (4, 5)], "PR"))


def free_rotation(kind, angle, nlgeom):
    elem, sect, _, _ = BEAMS[kind]
    step = "*STEP,NLGEOM\n*STATIC\n0.1,1.,1.e-6,0.1\n" if nlgeom else "*STEP\n*STATIC\n"
    return (f"*HEADING\n{kind} hanging from a rotated UBUSH node\n{NODES}4,100.,0.,0.\n"
            f"{elem}{UBUSH}1.e8,1.e8,1.e8,1.e10,1.e10,1.e10\n{MATERIAL}{sect}"
            f"*NSET,NSET=PR\n1,3,4\n{step}*BOUNDARY\n4,1,5,0.\n4,6,6,{angle}\n"
            "*NODE PRINT,NSET=PR\nU,RF\n*END STEP\n")


SPC_MPC_CHAIN = """*HEADING
prescribed rotation -> UBUSH -> rotation-dependent MPC -> UBUSH -> ground
*NODE
4,100.,0.,0.
30,100.,0.,0.
32,100.,0.,0.
31,100.,0.,0.
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
10,30,4
11,31,32
*USER SECTION,ELSET=BUSH,CONSTANTS=6
1.e8,1.e8,1.e8,1.e10,1.e10,1.e10
*EQUATION
2
30,6,1.,32,6,-1.
*NSET,NSET=PR
30,32
*STEP
*STATIC
*BOUNDARY
31,1,6,0.
4,1,5,0.
4,6,6,0.01
30,1,5,0.
32,1,5,0.
*NODE PRINT,NSET=PR
U
*END STEP
"""


def solve(exe: Path, deck: str) -> tuple[str, str]:
    with tempfile.TemporaryDirectory(prefix="ccx-beam-rotdof-") as tmp:
        folder = Path(tmp)
        (folder / "job.inp").write_text(deck, encoding="ascii")
        run = subprocess.run([str(exe), "job"], cwd=folder, capture_output=True,
                             text=True, timeout=300, check=False)
        dat = folder / "job.dat"
        text = dat.read_text(encoding="ascii", errors="replace") if dat.exists() else ""
        if "Job finished" not in run.stdout:
            raise SystemExit(f"run failed:\n{deck.splitlines()[1]}\n{run.stdout[-3000:]}")
        return run.stdout, text


def node_rows(dat: str) -> list[dict[int, list[float]]]:
    out = []
    for block in re.split(r"displacements \(", dat)[1:]:
        rows = {}
        for line in block.splitlines()[2:]:
            parts = line.split()
            if not parts or not parts[0].isdigit():
                break
            rows[int(parts[0])] = [float(v) for v in parts[1:]]
        out.append(rows)
    return out


def close(a: float, b: float, rel: float, absol: float = 1e-12) -> bool:
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), absol)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()

    for kind in BEAMS:
        ref = node_rows(solve(exe, knot_reference(kind))[1])
        out, dat = solve(exe, ubush_joint(kind))
        if "knot rotations exposed" not in out:
            raise SystemExit(f"{kind}: no knot-rotation exposure reported")
        joint = node_rows(dat)
        for i, (dof, _) in enumerate(LOADS):
            comp = 0 if dof == 1 else 2
            if dof in (1, 3, 5):
                a, b = joint[i][3][comp], ref[i][3][comp]
                # the reference stub adds axial length 0.5 to 1 in 100
                if not close(a, b, 2e-3 if dof == 1 else 1e-6):
                    raise SystemExit(f"{kind} load dof {dof}: joint {a} vs knot {b}")
            k = dof - 1 if dof in (4, 5) else None
            if k is not None:
                beam, bush = joint[i][3][k], joint[i][4][k]
                if bush == 0. or not close(beam, bush, 1e-6):
                    raise SystemExit(f"{kind} dof {dof}: beam node rotation {beam}, UBUSH {bush}")
        shell = node_rows(solve(exe, shell_joint(kind))[1])
        for i, k in ((0, 4), (1, 3)):  # bending (dof 5), torque (dof 4)
            got, exp = shell[i][3][k], joint[2 + i][3][k]
            if not close(got, exp, 1e-3):
                raise SystemExit(f"{kind} shell joint dof {k + 1}: {got} vs UBUSH {exp}")
        print(f"PASS {kind} joint with UBUSH and native MITC4+ shell matches a standard knot")

        rows = node_rows(solve(exe, free_rotation(kind, 1.0, True))[1])
        n1 = rows[-1][1]
        exp = (100. - 100. * math.cos(1.), -100. * math.sin(1.))
        if not (close(n1[0], exp[0], 1e-6) and close(n1[1], exp[1], 1e-6)):
            raise SystemExit(f"{kind} NLGEOM rigid rotation: node 1 {n1[:2]}, expected {exp}")
        _, dat = solve(exe, free_rotation(kind, 1.0, True))
        rf = re.split(r"forces \(fx,fy,fz\)", dat)[-1]
        vals = [abs(float(v)) for line in rf.splitlines()[2:5] for v in line.split()[1:4]]
        if not vals or max(vals) > 1e-5:
            raise SystemExit(f"{kind} NLGEOM rigid rotation produced reactions {vals}")
        print(f"PASS {kind} NLGEOM 1 rad rigid rotation through the joint")

        rows = node_rows(solve(exe, free_rotation(kind, 0.01, False))[1])
        if not close(rows[-1][1][1], -1.0, 1e-6):
            raise SystemExit(f"{kind} linear prescribed rotation: node 1 u2 {rows[-1][1][1]}")
        print(f"PASS {kind} linear prescribed rotation through the joint")

    rows = node_rows(solve(exe, SPC_MPC_CHAIN)[1])
    if not (close(rows[-1][30][5], 0.005, 1e-9) and close(rows[-1][32][5], 0.005, 1e-9)):
        raise SystemExit(f"rotation-dependent MPC force lost: {rows[-1]}")
    print("PASS prescribed rotation reaches an MPC-dependent rotational DOF")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
