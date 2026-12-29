#!/usr/bin/env python3
"""Check linear and objective NLGEOM behavior for the UBUSH element."""

from __future__ import annotations

import argparse
import re
import subprocess
import tempfile
from pathlib import Path


DECK = """*HEADING
Linear UBUSH rotated-frame check
*NODE,NSET=ALL
1,0,0,0
2,0,0,0
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
1,1,2
*ORIENTATION,NAME=ROT
0.,1.,0.,-1.,0.,0.
*USER SECTION,ELSET=BUSH,ORIENTATION=ROT,CONSTANTS=6
1000.,2000.,3000.,4000.,5000.,6000.
*BOUNDARY
1,1,6
*STEP
*STATIC
*CLOAD
2,1,2000.
2,2,1000.
2,3,3000.
2,4,4000.
2,5,5000.
2,6,6000.
*NODE PRINT,NSET=ALL
U
*END STEP
"""

NLGEOM_ANGLE = """*HEADING
UBUSH finite relative rotation check
*NODE,NSET=ALL
1,0,0,0
2,0,0,0
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
1,1,2
*ORIENTATION,NAME=ROT
0.,1.,0.,-1.,0.,0.
*USER SECTION,ELSET=BUSH,ORIENTATION=ROT,CONSTANTS=6
1000.,2000.,3000.,4000.,5000.,6000.
*BOUNDARY
1,1,6
2,1,3
2,4,4
2,6,6
*STEP,NLGEOM
*STATIC
0.1,1.,1.e-6,0.1
*CLOAD
2,5,4000.
*NODE PRINT,NSET=ALL
U
*END STEP
"""

NLGEOM_RIGID = """*HEADING
UBUSH noncoincident rigid-body rotation check
*NODE,NSET=ALL
1,0,0,0
2,1,0,0
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
1,1,2
*USER SECTION,ELSET=BUSH,CONSTANTS=6
1000.,2000.,3000.,4000.,5000.,6000.
*BOUNDARY
1,1,5,0.
1,6,6,1.5707963267948966
2,1,1,-1.
2,2,2,1.
2,3,3,0.
2,5,5,0.
2,6,6,1.5707963267948966
*STEP,NLGEOM
*STATIC
0.1,1.,1.e-6,0.1
*NODE PRINT,NSET=ALL
U,RF
*END STEP
"""

LINEAR_OFFSET = """*HEADING
UBUSH linear offset coupling check
*NODE,NSET=ALL
1,0,0,0
2,1,0,0
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
1,1,2
*USER SECTION,ELSET=BUSH,CONSTANTS=6
1000.,2000.,3000.,4000.,5000.,6000.
*BOUNDARY
1,1,5
1,6,6,0.1
2,1,1
2,3,6
*STEP
*STATIC
0.1,1.,1.e-6,0.1
*NODE PRINT,NSET=ALL
U
*END STEP
"""

MIXED_SHELL_BUSH = """*HEADING
UBUSH with rigid shell rings
*NODE,NSET=ALL
1,0,0,0
2,0,0,1
3,0,1,1
4,0,1,0
5,1,0,0
6,1,0,1
7,1,1,1
8,1,1,0
9,0,0,0
10,0,0,0
*ELEMENT,TYPE=S4,ELSET=LEFT
1,1,2,3,4
*ELEMENT,TYPE=S4,ELSET=RIGHT
2,5,6,7,8
*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6
*ELEMENT,TYPE=UBUSH,ELSET=BUSH
3,9,10
*ORIENTATION,NAME=ROT
1.,0.,0.,0.,1.,0.
*USER SECTION,ELSET=BUSH,ORIENTATION=ROT,CONSTANTS=6
1000.,2000.,3000.,4000.,5000.,6000.
*NSET,NSET=LEFT_RING
1,2,3,4
*NSET,NSET=RIGHT_RING
5,6,7,8
*RIGID BODY,REF NODE=9,NSET=LEFT_RING
*RIGID BODY,REF NODE=10,NSET=RIGHT_RING
*MATERIAL,NAME=MAT
*ELASTIC
1000.,0.3
*SHELL SECTION,ELSET=LEFT,MATERIAL=MAT,FORM=MITC4+
0.1
*SHELL SECTION,ELSET=RIGHT,MATERIAL=MAT,FORM=MITC4+
0.1
*STEP
*STATIC
*BOUNDARY
9,1,6,0.
10,1,6,0.
*END STEP
"""


def solve(exe: Path, deck: str, prefix: str) -> tuple[str, str]:
    with tempfile.TemporaryDirectory(prefix=prefix) as tmp:
        folder = Path(tmp)
        (folder / "ubush.inp").write_text(deck, encoding="ascii")
        run = subprocess.run([str(exe), "ubush"], cwd=folder,
                             capture_output=True, text=True, timeout=120,
                             check=False)
        dat = (folder / "ubush.dat").read_text(
            encoding="ascii", errors="replace") if (folder / "ubush.dat").exists() else ""
        return run.stdout, dat


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    args = parser.parse_args()
    exe = args.ccx.resolve()
    output, dat = solve(exe, DECK, "ccx-ubush-linear-")
    if "Job finished" not in output:
        raise SystemExit(f"linear UBUSH run failed:\n{output[-3000:]}")
    rows = re.findall(r"^\s*2\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s*$", dat, re.M)
    if not rows:
        raise SystemExit("UBUSH nodal displacement row was not found")
    actual = [float(value) for value in rows[-1]]
    expected = [1.0, 1.0, 1.0, 0.8, 1.25, 1.0]
    if max(abs(a - e) for a, e in zip(actual, expected)) > 1e-8:
        raise SystemExit(f"linear UBUSH mismatch: got {actual}, expected {expected}")
    print("PASS UBUSH six-DOF rotated-frame stiffness:", actual)

    output, dat = solve(exe, LINEAR_OFFSET, "ccx-ubush-offset-")
    if "Job finished" not in output:
        raise SystemExit(f"linear offset UBUSH run failed:\n{output[-3000:]}")
    rows = re.findall(r"^\s*2\s+[-+0-9.E]+\s+([-+0-9.E]+)", dat, re.M)
    if not rows or abs(float(rows[-1]) - 0.1) > 1e-7:
        raise SystemExit(f"linear UBUSH offset coupling mismatch: {rows[-1:]}")
    print("PASS linear UBUSH offset-induced translation-rotation coupling")

    output, dat = solve(exe, NLGEOM_ANGLE, "ccx-ubush-angle-")
    if "Job finished" not in output:
        raise SystemExit(f"NLGEOM finite-rotation run failed:\n{output[-3000:]}")
    rows = re.findall(r"^\s*2(?:\s+[-+0-9.E]+){4}\s+([-+0-9.E]+)", dat, re.M)
    if not rows or abs(float(rows[-1]) - 1.0) > 1e-7:
        raise SystemExit(f"NLGEOM rotational spring mismatch: {rows[-1:]}")
    print("PASS UBUSH NLGEOM relative rotation: 1 radian")

    output, dat = solve(exe, NLGEOM_RIGID, "ccx-ubush-rigid-")
    if "Job finished" not in output:
        raise SystemExit(f"NLGEOM rigid-motion run failed:\n{output[-3000:]}")
    rows = re.findall(r"^\s*2\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)", dat, re.M)
    if not rows:
        raise SystemExit("NLGEOM rigid-motion displacement row was not found")
    final = [float(value) for value in rows[-1]]
    expected_rigid = [-1.0, 1.0, 0.0, 0.0]
    if max(abs(a - e) for a, e in zip(final, expected_rigid)) > 1e-7:
        raise SystemExit(f"NLGEOM rigid-motion response mismatch: {final}")
    force_block = dat.rsplit("forces (fx,fy,fz)", 1)[-1]
    force_rows = re.findall(r"^\s*[12]\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s+([-+0-9.E]+)\s*$", force_block, re.M)
    if len(force_rows) < 2 or max(abs(float(value)) for row in force_rows[-2:] for value in row) > 1e-6:
        raise SystemExit("NLGEOM rigid-body motion produced nonzero translational reactions")
    print("PASS UBUSH NLGEOM objectivity with noncoincident nodes")

    output, _ = solve(exe, MIXED_SHELL_BUSH, "ccx-ubush-shell-joint-")
    if "Job finished" not in output:
        raise SystemExit(f"mixed shell/UBUSH run failed:\n{output[-3000:]}")
    print("PASS UBUSH joint with rigid shell rings")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
