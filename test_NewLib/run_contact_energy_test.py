#!/usr/bin/env python3
"""Check the contact energy of face-to-face contact in implicit dynamics.

Two unit cubes without friction are slowly pressed together by a force F. The
contact springs with stiffness K then store F**2/(2*K) and dissipate nothing.
A wrong contact energy also upsets the energy balance that controls the
increments, so that the calculation stops.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

FORCE = 100.
STIFFNESS = 1.E7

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
*SURFACE,NAME=MASTER
1,S2
*SURFACE,NAME=SLAVE
2,S1
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.
*DENSITY
7.8E-9
*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL
*SURFACE INTERACTION,NAME=SI
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
{stiffness}
*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE
SLAVE,MASTER
*AMPLITUDE,NAME=RAMP
0.,0.,1.E-4,1.
*BOUNDARY
NALL,1,2
BOTTOM,3,3
*STEP,NLGEOM,INC=1000
*DYNAMIC{direct}
5.E-6,1.E-4
*DLOAD,AMPLITUDE=RAMP
2,P2,{force}
*END STEP
"""


def run(ccx, direct):
    with tempfile.TemporaryDirectory(prefix="ccx_energy_") as folder:
        Path(folder, "job.inp").write_text(MODEL.format(
            stiffness=STIFFNESS, direct=direct, force=FORCE))
        result = subprocess.run([str(ccx), "job"], cwd=folder, text=True,
                                capture_output=True, timeout=60,
                                env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = result.stdout + result.stderr
    assert result.returncode == 0, log[-3000:]

    def values(name):
        found = re.findall(re.escape(name) + r"\s*=\s*(\S+)", log)
        assert found, (name, log[-3000:])
        return [float(x) for x in found]

    return (values("elastic contact energy"),
            values("energy lost due to friction"),
            values("energy balance (relative)"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    ccx = parser.parse_args().ccx.resolve()

    exact = FORCE**2 / (2. * STIFFNESS)
    for direct in (",DIRECT", ""):
        contact, friction, balance = run(ccx, direct)
        assert abs(contact[-1] - exact) < 0.01 * exact, (contact[-1], exact)
        assert all(x == 0. for x in friction), friction
        assert max(balance) < 1., balance  # percent

    print("contact energy tests passed")


if __name__ == "__main__":
    main()
