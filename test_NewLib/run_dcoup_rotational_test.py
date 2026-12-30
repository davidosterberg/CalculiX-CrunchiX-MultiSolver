#!/usr/bin/env python3
"""*DISTRIBUTING COUPLING,ROTATIONAL: linearized RBE3 rotations.

A ring of n equally weighted nodes (radius R, x-y plane), each grounded by
springs k in x, y and z, is coupled to a reference node. Analytical answers:

- force F at the centred reference:   u = F/(n k)
- torque Mz:                          theta_z = Mz/(n k R^2)
- bending moment Mx:                  theta_x = 2 Mx/(n k R^2)
- force Fx at a reference offset h along z: the ring carries Fx and the
  moment h Fx about y, so theta_y = h Fx/(k sum x_i^2) and
  u_ref,x = Fx/(n k) + theta_y h

A B32 hanging from the reference node (a beam node, which gets a knot) passes
a torque and a shear force from its free end into the ring: the reference
rotations are the analytical ones and the free-end deflection is the coupling
motion plus the deflection of the same beam clamped at a standard knot. Collinear coupling nodes are rejected, and a
coupling without ROTATIONAL is unchanged (translations only).
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

N, R, K = 8, 50.0, 1000.0
RING = [(100 + i, R * math.cos(2 * math.pi * i / N), R * math.sin(2 * math.pi * i / N))
        for i in range(N)]


def ring_block(ref_z=0.0, rotational=True, springs=True, collinear=False):
    nodes = ["*NODE", f"1,0.,0.,{ref_z}"]
    for n, x, y in RING:
        if collinear:
            x, y = (n - 100) * 10.0, 0.0
        nodes.append(f"{n},{x:.12g},{y:.12g},0.")
    lines = nodes + ["*ELEMENT,TYPE=DCOUP3D,ELSET=EDC", "9,1",
                     "*NSET,NSET=RING", ",".join(str(n) for n, _, _ in RING),
                     "*DISTRIBUTING COUPLING,ELSET=EDC" + (",ROTATIONAL" if rotational else ""),
                     "RING,1."]
    if springs:
        eid = 200
        for dof in (1, 2, 3):
            lines.append(f"*ELEMENT,TYPE=SPRING1,ELSET=S{dof}")
            for n, _, _ in RING:
                lines.append(f"{eid},{n}")
                eid += 1
            lines += [f"*SPRING,ELSET=S{dof}", f"{dof}", f"{K}"]
    return "\n".join(lines) + "\n"


def step(cards, printset="PR"):
    return (f"*STEP\n*STATIC\n*CLOAD,OP=NEW\n{cards}"
            f"*NODE PRINT,NSET={printset}\nU\n*END STEP\n")


def solve(exe: Path, deck: str, expect_error: bool = False) -> tuple[str, str]:
    with tempfile.TemporaryDirectory(prefix="ccx-dcoup-rot-") as tmp:
        folder = Path(tmp)
        (folder / "job.inp").write_text(deck, encoding="ascii")
        run = subprocess.run([str(exe), "job"], cwd=folder, capture_output=True,
                             text=True, timeout=300, check=False)
        dat = folder / "job.dat"
        text = dat.read_text(encoding="ascii", errors="replace") if dat.exists() else ""
        if not expect_error and "Job finished" not in run.stdout:
            raise SystemExit(f"run failed:\n{deck.splitlines()[0:3]}\n{run.stdout[-3000:]}")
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


def check(name, got, exp, rel=1e-6):
    if abs(got - exp) > rel * max(abs(exp), 1e-30):
        raise SystemExit(f"{name}: got {got}, expected {exp}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()

    # ring with the reference node at the centroid
    deck = (ring_block() + "*NSET,NSET=PR\n1\n"
            + step("1,1,100.\n") + step("1,6,1.e4\n") + step("1,4,1.e4\n"))
    rows = node_rows(solve(exe, deck)[1])
    check("translation", rows[0][1][0], 100. / (N * K))
    check("torque", rows[1][1][5], 1.e4 / (N * K * R * R))
    check("bending", rows[2][1][3], 2 * 1.e4 / (N * K * R * R))
    print("PASS ring: translation, torque and bending match the analytical RBE3 values")

    # reference node offset along z
    h = 30.0
    deck = ring_block(ref_z=h) + "*NSET,NSET=PR\n1\n" + step("1,1,100.\n")
    rows = node_rows(solve(exe, deck)[1])
    sum_x2 = sum(x * x for _, x, _ in RING)
    theta_y = h * 100. / (K * sum_x2)
    check("offset rotation", rows[0][1][4], theta_y)
    check("offset translation", rows[0][1][0], 100. / (N * K) + theta_y * h)
    print("PASS ring: reference node offset (moment of the force about the centroid)")

    # without ROTATIONAL the reference rotations are not coupled (unchanged)
    out, dat = solve(exe, ring_block(rotational=False) + "*NSET,NSET=PR\n1\n"
                     + step("1,1,100.\n"))
    check("translational coupling unchanged", node_rows(dat)[0][1][0], 100. / (N * K))
    print("PASS coupling without ROTATIONAL unchanged")

    # collinear coupling nodes
    out, _ = solve(exe, ring_block(collinear=True) + "*NSET,NSET=PR\n1\n"
                   + step("1,1,100.\n"), expect_error=True)
    if "lie on a line" not in out:
        raise SystemExit(f"collinear coupling nodes not rejected:\n{out[-2000:]}")
    print("PASS collinear coupling nodes rejected")

    # B32 hanging from the reference node (node 1, z=0) to node 3 (z=-100),
    # loaded at its free end; the ring springs carry the load
    beam = """*NODE
2,0.,0.,-50.
3,0.,0.,-100.
*ELEMENT,TYPE=B32,ELSET=EB
1,1,2,3
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*BEAM SECTION,ELSET=EB,MATERIAL=STEEL,SECTION=CIRC
10.,10.
1.,0.,0.
*NSET,NSET=PR
1,3
"""
    deck = ring_block() + beam + step("3,6,1.e4\n") + step("3,1,10.\n")
    out, dat = solve(exe, deck)
    if "knot rotations exposed" not in out:
        raise SystemExit("no knot generated in the beam reference node")
    joint = node_rows(dat)
    check("beam torque into the coupling", joint[0][1][5], 1.e4 / (N * K * R * R))
    sum_x2 = sum(x * x for _, x, _ in RING)
    theta_y = -100. * 10. / (K * sum_x2)
    check("beam shear: reference rotation", joint[1][1][4], theta_y)
    # the same beam clamped at a standard knot in node 1, loaded the same way
    knot = """*NODE
1,0.,0.,0.
2,0.,0.,-50.
3,0.,0.,-100.
8,0.,0.,0.5
9,0.,0.,1.
*ELEMENT,TYPE=B32,ELSET=EB
1,1,2,3
*ELEMENT,TYPE=B32,ELSET=STUB
2,1,8,9
*MATERIAL,NAME=STEEL
*ELASTIC
210000.,0.3
*BEAM SECTION,ELSET=EB,MATERIAL=STEEL,SECTION=CIRC
10.,10.
1.,0.,0.
*BEAM SECTION,ELSET=STUB,MATERIAL=STEEL,SECTION=CIRC
4.,4.
1.,0.,0.
*BOUNDARY
1,1,6
*NSET,NSET=PR
3
""" + step("3,1,10.\n")
    delta = node_rows(solve(exe, knot)[1])[0][3][0]
    check("beam shear: free-end deflection", joint[1][3][0],
          10. / (N * K) - 100. * theta_y + delta)
    print("PASS B32 end as reference node: torque and shear transferred, "
          "deflection = coupling + knot-clamped beam")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
