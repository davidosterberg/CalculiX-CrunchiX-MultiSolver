#!/usr/bin/env python3
"""*DISTRIBUTING COUPLING with DOF=6 (default) and DOF=3.

DOF=6 couples the reference rotations too (linearized RBE3). A ring of n
equally weighted nodes (radius R, x-y plane), each grounded by springs k in
x, y and z, is coupled to a reference node. Analytical answers:

- force F at the centred reference:   u = F/(n k)
- torque Mz:                          theta_z = Mz/(n k R^2)
- bending moment Mx:                  theta_x = 2 Mx/(n k R^2)
- force Fx at a reference offset h along z: the ring carries Fx and the
  moment h Fx about y, so theta_y = h Fx/(k sum x_i^2) and
  u_ref,x = Fx/(n k) + theta_y h

A B32 hanging from the reference node (a beam node, which gets a knot) passes
a torque and a shear force from its free end into the ring: the reference
rotations are the analytical ones and the free-end deflection is the coupling
motion plus the deflection of the same beam clamped at a standard knot.

DOF=3 and *COMPATIBILITY,VERSION=2.24 give the translation-only coupling of
CalculiX 2.24 (an offset reference node carries no moment); DOF=6 overrides
the compatibility default. Collinear coupling nodes are rejected with DOF=6
and accepted with DOF=3; other DOF values are rejected.

Official deck beammrlin_same puts two distributing couplings and mean
rotation MPCs on the same four nodes. With DOF=6 the MPCs depend on each
other cyclically: the cascade must stop at once with an error recommending
DOF=3 (it used to loop endlessly); as shipped, with DOF=3, the deck runs.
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


def ring_block(ref_z=0.0, dof=None, springs=True, collinear=False, compat=False):
    nodes = (["*COMPATIBILITY", "VERSION=2.24"] if compat else []) + \
        ["*NODE", f"1,0.,0.,{ref_z}"]
    for n, x, y in RING:
        if collinear:
            x, y = (n - 100) * 10.0, 0.0
        nodes.append(f"{n},{x:.12g},{y:.12g},0.")
    lines = nodes + ["*ELEMENT,TYPE=DCOUP3D,ELSET=EDC", "9,1",
                     "*NSET,NSET=RING", ",".join(str(n) for n, _, _ in RING),
                     "*DISTRIBUTING COUPLING,ELSET=EDC" + (f",DOF={dof}" if dof else ""),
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


def solve(exe: Path, deck: str, expect_error: bool = False,
          timeout: int = 300) -> tuple[str, str]:
    with tempfile.TemporaryDirectory(prefix="ccx-dcoup-rot-") as tmp:
        folder = Path(tmp)
        (folder / "job.inp").write_text(deck, encoding="ascii")
        try:
            run = subprocess.run([str(exe), "job"], cwd=folder, capture_output=True,
                                 text=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired:
            raise SystemExit(f"run did not finish within {timeout} s:\n{deck.splitlines()[0:3]}")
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

    # DOF=3 and the 2.24 compatibility default: translations only, the
    # offset force carries no moment; DOF=6 overrides the compatibility
    for label, kwargs in (("DOF=3", {"dof": 3}),
                          ("*COMPATIBILITY,VERSION=2.24", {"compat": True})):
        _, dat = solve(exe, ring_block(ref_z=h, **kwargs) + "*NSET,NSET=PR\n1\n"
                       + step("1,1,100.\n"))
        row = node_rows(dat)[0][1]
        check(f"{label}: translation", row[0], 100. / (N * K))
        if any(abs(v) > 1e-14 for v in row[3:6]):
            raise SystemExit(f"{label}: reference rotations coupled: {row[3:6]}")
    _, dat = solve(exe, ring_block(ref_z=h, dof=6, compat=True) + "*NSET,NSET=PR\n1\n"
                   + step("1,1,100.\n"))
    check("DOF=6 under compatibility", node_rows(dat)[0][1][4], theta_y)
    print("PASS DOF=3 and *COMPATIBILITY,VERSION=2.24: translation-only coupling; "
          "DOF=6 overrides")

    # collinear coupling nodes: rejected with DOF=6, accepted with DOF=3
    out, _ = solve(exe, ring_block(collinear=True) + "*NSET,NSET=PR\n1\n"
                   + step("1,1,100.\n"), expect_error=True)
    if "lie on a line" not in out or "DOF=3" not in out:
        raise SystemExit(f"collinear coupling nodes not rejected:\n{out[-2000:]}")
    _, dat = solve(exe, ring_block(collinear=True, dof=3) + "*NSET,NSET=PR\n1\n"
                   + step("1,1,100.\n"))
    check("collinear, DOF=3", node_rows(dat)[0][1][0], 100. / (N * K))
    out, _ = solve(exe, ring_block(dof=4) + "*NSET,NSET=PR\n1\n" + step("1,1,100.\n"),
                   expect_error=True)
    if "DOF must be 3 or 6" not in out:
        raise SystemExit(f"DOF=4 not rejected:\n{out[-2000:]}")
    print("PASS collinear nodes rejected with DOF=6 and accepted with DOF=3; DOF=4 rejected")

    # cyclic MPC dependency: official deck beammrlin_same without DOF=3
    official = (Path(__file__).resolve().parents[1] / "test" / "beammrlin_same.inp"
                ).read_text(encoding="ascii")
    if ",DOF=3" not in official:
        raise SystemExit("test/beammrlin_same.inp no longer states DOF=3")
    out, _ = solve(exe, official.replace(",DOF=3", ""), expect_error=True, timeout=60)
    if ("depend" not in out or "cyclically" not in out
            or "DOF=3 to couple the translations only" not in out):
        raise SystemExit(f"cyclic MPC dependency not reported:\n{out[-2000:]}")
    if len(out) > 100000:
        raise SystemExit(f"cyclic MPC dependency: {len(out)} characters of output")
    solve(exe, official, timeout=60)
    print("PASS cyclic MPC dependency stops with an error recommending DOF=3; "
          "the deck runs with DOF=3")

    # a long legitimate cascade (1000 chained equations) must not stop
    n = 1000
    chain = ["*NODE"] + [f"{i},{float(i)},0.,0." for i in range(1, n + 2)]
    for dof in (1, 2, 3):
        chain += [f"*ELEMENT,TYPE=SPRING1,ELSET=S{dof}", f"{dof},{n + 1}",
                  f"*SPRING,ELSET=S{dof}", f"{dof}", f"{K}"]
    chain.append("*EQUATION")
    for i in range(1, n + 1):
        chain += ["2", f"{i},1,1.,{i + 1},1,-1."]
    chain += ["*NSET,NSET=PR", "1"]
    out, dat = solve(exe, "\n".join(chain) + "\n" + step("1,1,100.\n"), timeout=120)
    if "zero coefficient" in out:
        raise SystemExit("long equation chain needed zero-coefficient repairs")
    check("1000-deep equation chain", node_rows(dat)[0][1][0], 100. / K)
    print("PASS 1000-deep equation chain cascades without stopping")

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
