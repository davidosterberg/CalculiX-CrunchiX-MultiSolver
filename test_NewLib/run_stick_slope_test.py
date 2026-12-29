#!/usr/bin/env python3
"""Check the stick slope of tied and frictional penalty contact.

Two unit cubes are pressed together and sheared across their contact face.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

E = 210000.
SHEAR = 0.01

MODEL = """*NODE,NSET=NALL
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
11,0.,0.,1.
12,1.,0.,1.
13,1.,1.,1.
14,0.,1.,1.
15,0.,0.,2.
16,1.,0.,2.
17,1.,1.,2.
18,0.,1.,2.
*ELEMENT,TYPE=C3D8,ELSET=EALL
1,1,2,3,4,5,6,7,8
2,11,12,13,14,15,16,17,18
*NSET,NSET=BOTTOM
1,2,3,4
*NSET,NSET=TOP
15,16,17,18
*SURFACE,NAME=MASTER
1,S2
*SURFACE,NAME=SLAVE
2,S1
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE INTERACTION,NAME=SI
{interaction}
*CONTACT PAIR,INTERACTION=SI,TYPE={contact}
SLAVE,MASTER
"""

STEP = """*STEP
*STATIC
{change}*BOUNDARY
BOTTOM,1,3
TOP,1,1,{shear}
TOP,2,2
TOP,3,3,-0.001
*NODE PRINT,NSET=BOTTOM,TOTALS=ONLY
RF
*END STEP
"""

TIED = "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED\n"
LINEAR = "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.E7,1.\n"
S2S, N2S = "SURFACE TO SURFACE", "NODE TO SURFACE"
WARNING = "WARNING reading *CONTACT PAIR: no stick slope"


def run(ccx, interaction, contact=S2S, changes=("",), accepted=True):
    with tempfile.TemporaryDirectory(prefix="ccx_stick_") as folder:
        steps = "".join(STEP.format(change=c, shear=SHEAR) for c in changes)
        Path(folder, "job.inp").write_text(
            MODEL.format(interaction=interaction, contact=contact) + steps)
        result = subprocess.run([str(ccx), "job"], cwd=folder, text=True,
                                capture_output=True, timeout=60,
                                env=dict(os.environ, OMP_NUM_THREADS="1"))
        log = result.stdout + result.stderr
        assert (result.returncode == 0) == accepted, log
        if not accepted:
            return None, log
        rows = [line.split() for line in Path(folder, "job.dat").read_text().splitlines()]
        forces = [[float(x) for x in row] for row in rows
                  if len(row) == 3 and row[0][-1].isdigit()]
        assert len(forces) == len(changes), forces
        return forces[-1], log


def same(a, b):
    assert all(abs(x - y) <= 1e-6 * max(1., abs(y)) for x, y in zip(a, b)), (a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    ccx = parser.parse_args().ccx.resolve()

    # Tied contact without *FRICTION. A soft tie carries slope*area*slip.
    soft, log = run(ccx, TIED + "1.E7,100.")
    assert abs(abs(soft[0]) - 100. * SHEAR) < 0.01 * 100. * SHEAR, soft
    assert WARNING not in log and "*FRICTION" not in log, log

    explicit, log = run(ccx, TIED + f"1.E7,{E / 2}")
    assert abs(explicit[0]) > 100., explicit
    default, log = run(ccx, TIED + "1.E7")
    assert WARNING in log, log
    same(default, explicit)

    # Friction on another interaction must not hide a missing slope.
    other, log = run(ccx, TIED + "1.E7\n*SURFACE INTERACTION,NAME=OTHER\n"
                     + LINEAR + f"*FRICTION\n0.2,{E / 2}")
    assert WARNING in log, log
    same(other, explicit)

    # Existing decks with *FRICTION keep working; the coefficient is ignored.
    for data in (f"0.2,{E / 2}", f"1.E-4,{E / 2}", f",{E / 2}"):
        legacy, log = run(ccx, TIED + "1.E7\n*FRICTION\n" + data)
        assert WARNING not in log and "not needed" in log, log
        same(legacy, explicit)
    kept, _ = run(ccx, TIED + f"1.E7,{E / 2}\n*FRICTION\n0.2")
    same(kept, explicit)

    _, log = run(ccx, TIED + "1.E7,-1.", accepted=False)
    assert "*ERROR reading *SURFACE BEHAVIOR" in log, log

    # A change to tied contact in a step.
    change = "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI\n" + TIED
    a, log = run(ccx, LINEAR + "*FRICTION\n0.2", changes=("", change + "1.E7\n"))
    b, _ = run(ccx, LINEAR + f"*FRICTION\n0.2,{E / 2}",
               changes=("", change + f"1.E7,{E / 2}\n"))
    same(a, b)
    _, log = run(ccx, LINEAR, changes=("", change + "1.E7\n"), accepted=False)
    assert "frictionless contact cannot be" in log, log

    # Ordinary friction without a stick slope gets the documented default.
    for contact in (S2S, N2S):
        explicit, log = run(ccx, LINEAR + f"*FRICTION\n0.2,{E / 2}", contact)
        assert abs(explicit[0]) > 1., explicit
        assert WARNING not in log, log
        default, log = run(ccx, LINEAR + "*FRICTION\n0.2", contact)
        assert WARNING in log, log
        same(default, explicit)

    print("stick slope tests passed")


if __name__ == "__main__":
    main()
