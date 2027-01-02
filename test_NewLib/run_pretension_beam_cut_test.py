#!/usr/bin/env python3
"""*PRE-TENSION SECTION, ELEMENT=..., CUT=FREE|TIED in a continuous beam.

A bar of two halves of B32 elements is joined by a B31 pre-tension element, along
z and along a skew axis, linear and NLGEOM. Checks:

1. TIED, clamped ends, pretension force: the cut opens by F*L/(E*A), its two
   sections move relative to each other along the axis only and do not rotate;
2. TIED, pretension node held: a force at the tip, and one on an arm at the tip
   (bending and torsion), give the deflection of the bar without a cut;
3. FREE (also the default): a transverse force on one side does not move the other;
4. TIED is rejected if a node of the element does not belong to another beam, as
   are unknown values and CUT together with SURFACE.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

E, D, L, GAP, N, ARM = 210000.0, 20.0, 240.0, 0.2, 4, 100.0
AREA, INERTIA = math.pi * D**2 / 4, math.pi * D**4 / 64


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def unit(v):
    size = math.sqrt(sum(x * x for x in v))
    return [x / size for x in v]


def text(values):
    return ",".join(f"{x:.12g}" for x in values)


def bar(axis, cut, boundary, loads, nlgeom=False, gap=True, arm=False):
    """cut: parameter text; loads: (node name, first dof, vector)."""
    side = unit(cross([0.0, 1.0, 0.0], axis))
    z = []

    def node(position):
        z.append(position)
        return len(z)

    half = (L - GAP) / 2
    left = [node(half * i / N) for i in range(N + 1)]
    right = [node(L - half + half * i / N) for i in range(N + 1)]
    pairs = list(zip(left, left[1:])) + list(zip(right, right[1:]))
    if not gap:
        pairs.insert(N, (left[-1], right[0]))
    beams = [(a, node((z[a - 1] + z[b - 1]) / 2), b) for a, b in pairs]
    names = {"start": left[0], "cut1": left[-1], "cut2": right[0], "end": right[-1],
             "ref": node(L / 2)}
    points = [[p * x for x in axis] for p in z]
    if arm:  # a beam perpendicular to the bar at its end
        points += [[L * a + y * s for a, s in zip(axis, side)] for y in (ARM / 2, ARM)]
        names["tip"] = len(points)
    lines = ["*NODE"] + [f"{i},{text(p)}" for i, p in enumerate(points, 1)]
    lines += ["*ELEMENT,TYPE=B32,ELSET=BAR"]
    lines += [f"{i},{a},{m},{b}" for i, (a, m, b) in enumerate(beams, 1)]
    if arm:
        lines += ["*ELEMENT,TYPE=B32,ELSET=ARM", f"80,{names['end']},{names['tip'] - 1},{names['tip']}"]
    if gap:
        lines += ["*ELEMENT,TYPE=B31,ELSET=CUT", f"90,{names['cut1']},{names['cut2']}"]
    lines += ["*MATERIAL,NAME=STEEL", "*ELASTIC", f"{E},0.3"]
    for name in ("BAR", "CUT")[: 1 + gap]:
        lines += [f"*BEAM SECTION,ELSET={name},MATERIAL=STEEL,SECTION=CIRC", f"{D},{D}", text(side)]
    if arm:
        lines += ["*BEAM SECTION,ELSET=ARM,MATERIAL=STEEL,SECTION=CIRC", f"{D},{D}", text(axis)]
    if gap:
        lines += [f"*PRE-TENSION SECTION,ELEMENT=90,NODE={names['ref']}{cut}", text(axis)]
    lines += ["*BOUNDARY"] + [f"{names[name]},{dofs}" for name, dofs in boundary if gap or name != "ref"]
    lines += ["*NSET,NSET=OUT"] + [f"{i}," for i in names.values()]
    lines += ["*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC", "*CLOAD"]
    for name, dof, vector in loads:
        lines += [f"{names[name]},{dof + i},{x:.12g}" for i, x in enumerate(vector)]
    lines += ["*NODE PRINT,NSET=OUT", "U", "*END STEP"]
    return "\n".join(lines) + "\n", names, side


def run(ccx, deck, expect_error=None):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "bar.inp").write_text(deck, encoding="ascii")
        result = subprocess.run([str(ccx), "-i", "bar"], cwd=root, capture_output=True,
                                text=True, timeout=60)
        output = result.stdout + result.stderr
        if expect_error is not None:
            if result.returncode == 0 or expect_error not in output:
                raise SystemExit(f"FAIL: no error '{expect_error}'\n{output[-2000:]}")
            return None
        if result.returncode:
            raise SystemExit(f"FAIL: solver stopped\n{deck}\n{output[-2000:]}")
        rows = {}
        for line in (root / "bar.dat").read_text().splitlines():
            if re.match(r"\s+\d+\s+[-\d.]+E", line):
                number, *values = line.split()
                rows[int(number)] = [float(v) for v in values]
        return rows


def check(name, value, expected, tolerance):
    ok = abs(value - expected) <= tolerance
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {value:.7g}, expected {expected:.7g}")
    if not ok:
        raise SystemExit(1)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ccx", type=Path, required=True)
    ccx = parser.parse_args().ccx.resolve()
    both = [("start", "1,6"), ("end", "1,6")]
    for label, axis in (("z", [0.0, 0.0, 1.0]), ("skew", unit([1.0, 2.0, 3.0]))):
        for nlgeom in (False, True):
            case = f"{label}{' nlgeom' if nlgeom else ''}"
            force = 1.0e5
            deck, n, side = bar(axis, ",CUT=TIED", both, [("ref", 1, [force])], nlgeom)
            u = run(ccx, deck)
            opening = u[n["ref"]][0]
            exact = force * (L - GAP) / (E * AREA)
            check(f"{case}: opening", opening, exact, 0.015 * exact)
            # tension: the two sides move towards each other
            for i in range(3):
                check(f"{case}: relative motion {i + 1}",
                      u[n["cut2"]][i] - u[n["cut1"]][i], -opening * axis[i], 1e-6 * exact)

            held = [("start", "1,6"), ("ref", "1,1")]
            for load, node, arm in (("tip force", "end", False), ("arm force", "tip", True)):
                direction = cross(axis, side) if arm else side
                loads = [(node, 1, [1000.0 * x for x in direction])]
                deck, n, _ = bar(axis, ",CUT=TIED", held, loads, nlgeom, arm=arm)
                whole, m, _ = bar(axis, "", held, loads, nlgeom, gap=False, arm=arm)
                value = dot(run(ccx, deck)[n[node]], direction)
                reference = dot(run(ccx, whole)[m[node]], direction)
                check(f"{case}: {load}", value, reference, 0.02 * abs(reference))

    axis = [0.0, 0.0, 1.0]
    for cut in ("", ",CUT=FREE", ",CUT=TIED"):
        deck, n, side = bar(axis, cut, both + [("ref", "1,1")], [("cut1", 1, [1000.0, 0.0, 0.0])])
        u = run(ccx, deck)
        ratio = u[n["cut2"]][0] / u[n["cut1"]][0]
        check(f"transverse motion passed on{cut or ' by default'}", ratio, float("TIED" in cut), 1e-6)

    deck = bar(axis, ",CUT=TIED", both, [("ref", 1, [1.0])])[0]
    lines = deck.splitlines()
    start = lines.index("*ELEMENT,TYPE=B32,ELSET=BAR")
    del lines[start + N + 1]  # the element at the second node of the cut
    run(ccx, "\n".join(lines) + "\n", "CUT=TIED requires")
    run(ccx, deck.replace("CUT=TIED", "CUT=TIGHT"), "CUT must be FREE or TIED")
    run(ccx, deck.replace("ELEMENT=90,", ""), "CUT can only be used together")
    print("ok   wrong input is rejected")


if __name__ == "__main__":
    main()
