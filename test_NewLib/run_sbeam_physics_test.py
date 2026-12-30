#!/usr/bin/env python3
"""Physical check of the recovered B32 beam stresses (*EL VTU, SBEAM).

A 10-element B32 cantilever (circular section, d=10, L=100), clamped at its
first node, is loaded at the tip. At mid-span, every perimeter sample point of
the beam VTU is compared with beam theory at its physical position:

- axial force: sigma_axial = F/A
- transverse force: sigma_axial = -F (L-s) r_t / I, r_t the coordinate along
  the force (the orientation, sign and position of the neutral axis are
  checked; the 45-degree offset of the first implementation fails)
- torque: tangential shear T R / J

The tolerance is 12 % of the peak value, because CalculiX's own section
forces of circular B32 sections are a few percent off (bending moment about
8 % high, torque up to 10 %); the shear parts of transverse loads are not
checked. The beam is run along global x and along global y, so S must be
the global tensor (VTK order XX,YY,ZZ,XY,YZ,XZ). The centre-line
displacement U at the tip must equal CalculiX's own beam-node value
(*NODE PRINT).
"""

from __future__ import annotations

import argparse
import math
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

D, L, NEL = 10.0, 100.0, 10
R = D / 2
A = math.pi * R * R
I = math.pi * R**4 / 4
J = 2 * I
TOL = 0.12


def deck(axis: str, load: str) -> str:
    """Cantilever along global x or y; load given in global DOFs."""
    k = {"x": 0, "y": 1}[axis]
    lines = ["*NODE"]
    for i in range(2 * NEL + 1):
        c = [0.0, 0.0, 0.0]
        c[k] = L * i / (2 * NEL)
        lines.append(f"{i + 1},{c[0]:.6g},{c[1]:.6g},{c[2]:.6g}")
    lines.append("*ELEMENT,TYPE=B32,ELSET=EB")
    lines += [f"{e + 1},{2 * e + 1},{2 * e + 2},{2 * e + 3}" for e in range(NEL)]
    normal = "0.,1.,0." if axis == "x" else "1.,0.,0."
    lines += ["*MATERIAL,NAME=STEEL", "*ELASTIC", "210000.,0.3",
              "*BEAM SECTION,ELSET=EB,MATERIAL=STEEL,SECTION=CIRC", "10.,10.", normal,
              "*BOUNDARY", "1,1,6", "*STEP", "*STATIC", "*CLOAD",
              f"{2 * NEL + 1},{load}", "*NODE PRINT,NSET=TIP", "U", "*EL VTU", "SBEAM",
              "*END STEP"]
    lines[lines.index("*STEP"):lines.index("*STEP")] = ["*NSET,NSET=TIP", f"{2 * NEL + 1}"]
    return "\n".join(lines) + "\n"


def solve(exe: Path, text: str) -> tuple[list, list]:
    with tempfile.TemporaryDirectory(prefix="ccx-sbeam-") as tmp:
        folder = Path(tmp)
        (folder / "cant.inp").write_text(text, encoding="ascii")
        run = subprocess.run([str(exe), "cant"], cwd=folder, capture_output=True,
                             text=True, timeout=300, check=False)
        if "Job finished" not in run.stdout:
            raise SystemExit(f"run failed:\n{run.stdout[-3000:]}")
        root = ET.parse(folder / "cant_elements_beams.1.vtu").getroot()
        s_array = root.find('.//PointData/DataArray[@Name="S"]')
        if s_array is None or s_array.attrib.get("ComponentName0") != "XX":
            raise SystemExit("beam S array missing or without global component names")
        xyz = [float(v) for v in root.find(".//Points/DataArray").text.split()]
        s = [float(v) for v in s_array.text.split()]
        u = [float(v) for v in root.find('.//PointData/DataArray[@Name="U"]').text.split()]
        points = [(xyz[3 * i:3 * i + 3], s[6 * i:6 * i + 6], u[3 * i:3 * i + 3])
                  for i in range(len(xyz) // 3)]
        # CalculiX's own displacement of the beam tip node (*NODE PRINT)
        dat = (folder / "cant.dat").read_text()
        row = [l.split() for l in dat.splitlines()
               if l.split()[:1] == [str(2 * NEL + 1)]][-1]
        return points, [float(v) for v in row[1:4]]


def tensor(s6):
    xx, yy, zz, xy, yz, xz = s6
    return [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]


def check_case(exe, axis, load, expected, label):
    k = {"x": 0, "y": 1}[axis]
    e_axis = [0.0, 0.0, 0.0]
    e_axis[k] = 1.0
    points, tip_dat = solve(exe, deck(axis, load))
    mid = [p for p in points if abs(p[0][k] - L / 2) < 1e-6
           and math.hypot(*[p[0][j] for j in range(3) if j != k]) > 0.5 * R]
    if len(mid) < 12:
        raise SystemExit(f"{label}: only {len(mid)} perimeter points at mid-span")
    values, exps = [], []
    for x, s6, _ in mid:
        t = tensor(s6)
        if expected == "torque":
            r = [x[j] - (L / 2 if j == k else 0.0) for j in range(3)]
            rlen = math.sqrt(sum(c * c for c in r))
            # traction on the section: t . e_axis, its tangential part
            trac = [sum(t[i][j] * e_axis[j] for j in range(3)) for i in range(3)]
            tang = [e_axis[1] * r[2] - e_axis[2] * r[1], e_axis[2] * r[0] - e_axis[0] * r[2],
                    e_axis[0] * r[1] - e_axis[1] * r[0]]
            values.append(sum(trac[i] * tang[i] for i in range(3)) / rlen)
            exps.append(1.e4 * R / J)
        else:
            values.append(sum(e_axis[i] * t[i][j] * e_axis[j]
                              for i in range(3) for j in range(3)))
            exps.append(expected(x))
    peak = max(abs(v) for v in exps)
    worst = max(abs(v - e) for v, e in zip(values, exps))
    if worst > TOL * peak:
        rows = "\n".join(f"   at {x[0]:7.3f},{x[1]:7.3f},{x[2]:7.3f}: {v:9.3f} expected {e:9.3f}"
                         for (x, _, _), v, e in zip(mid, values, exps))
        raise SystemExit(f"{label}: error {worst:.3f} > {TOL:.0%} of {peak:.3f}\n{rows}")
    # centre-line displacement against CalculiX's beam-node value
    tip = [p for p in points if abs(p[0][k] - L) < 1e-6
           and math.hypot(*[p[0][j] for j in range(3) if j != k]) < 1e-9]
    scale = max(abs(v) for v in tip_dat)
    for j in range(3):
        if abs(tip[0][2][j] - tip_dat[j]) > 1e-5 * scale:
            raise SystemExit(f"{label}: centre-line U {tip[0][2]} differs from "
                             f"*NODE PRINT {tip_dat}")
    print(f"PASS {label}: max error {worst / peak:.1%} of peak; centre-line U matches *NODE PRINT")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    s = L / 2
    check_case(exe, "x", "1,1000.", lambda x: 1000. / A, "axial, beam along x")
    check_case(exe, "x", "3,100.", lambda x: -100. * (L - s) * x[2] / I,
               "transverse z, beam along x")
    check_case(exe, "x", "2,100.", lambda x: -100. * (L - s) * x[1] / I,
               "transverse y, beam along x")
    check_case(exe, "x", "4,1.e4", "torque", "torque, beam along x")
    check_case(exe, "y", "3,100.", lambda x: -100. * (L - s) * x[2] / I,
               "transverse z, beam along y")
    check_case(exe, "y", "1,100.", lambda x: -100. * (L - s) * x[0] / I,
               "transverse x, beam along y")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
