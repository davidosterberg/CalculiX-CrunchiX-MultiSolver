#!/usr/bin/env python3
"""Exercise native MITC3+/MITC4+ shell pressure loads."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


FLOAT = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?"


def deck(kind: str, label: str, nlgeom: bool) -> str:
    if kind == "S3":
        nodes = "1,0.,0.,0.\n2,1.,0.,0.\n3,0.,1.,0."
        elem = "1,1,2,3"
        form = "MITC3+"
    else:
        nodes = "1,0.,0.,0.\n2,1.,0.,0.\n3,1.,1.,0.\n4,0.,1.,0."
        elem = "1,1,2,3,4"
        form = "MITC4+"
    nl = ",NLGEOM=YES" if nlgeom else ""
    magnitude = "1.e-3" if nlgeom else "1."
    return f"""*HEADING
Native {kind} pressure load check
*NODE,NSET=N
{nodes}
*ELEMENT,TYPE={kind},ELSET=E
{elem}
*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={form}
0.1
*MATERIAL,NAME=M
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
*STEP{nl}
*STATIC
1.,1.,1.e-6,1.
*DLOAD
E,{label},{magnitude}
*NODE PRINT,NSET=N
U
*END STEP
"""


def body_deck(kind: str, centrifugal: bool) -> str:
    if kind == "S3":
        nodes = "1,0.,0.,0.\n2,1.,0.,0.\n3,0.,1.,0."
        elem = "1,1,2,3"
        form = "MITC3+"
    else:
        nodes = "1,0.,0.,0.\n2,1.,0.,0.\n3,1.,1.,0.\n4,0.,1.,0."
        elem = "1,1,2,3,4"
        form = "MITC4+"
    load = "E,CENTRIF,1.,0.,0.,0.,0.,0.,1." if centrifugal else "E,GRAV,1.,0.,0.,-1."
    return f"""*HEADING
Native {kind} {'centrifugal' if centrifugal else 'gravity'} load check
*NODE,NSET=N
{nodes}
*ELEMENT,TYPE={kind},ELSET=E
{elem}
*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={form}
0.1
*MATERIAL,NAME=M
*ELASTIC
210000.,0.3
*DENSITY
1.
*BOUNDARY
1,1,6,0.
*STEP
*STATIC
1.,1.,1.e-6,1.
*DLOAD
{load}
*NODE PRINT,NSET=N
U
*END STEP
"""


def displacements(dat: str) -> dict[int, list[float]]:
    marker = "displacements (v(i),i=1..ndof)"
    pos = dat.rfind(marker)
    if pos < 0:
        raise AssertionError("nodal displacement output is missing")
    result: dict[int, list[float]] = {}
    for line in dat[pos:].splitlines():
        match = re.match(rf"\s*(\d+)\s+({FLOAT}(?:\s+{FLOAT}){{5}})\s*$", line)
        if match:
            result[int(match.group(1))] = [float(v) for v in match.group(2).split()]
    if not result:
        raise AssertionError("could not parse nodal displacements")
    return result


def run(executable: Path, folder: Path, kind: str, label: str,
        nlgeom: bool, target: str = "E") -> dict[int, list[float]]:
    job = f"{kind.lower()}_{label.lower()}_{'nl' if nlgeom else 'lin'}_{target.lower()}"
    text = deck(kind, label, nlgeom).replace(f"\nE,{label},", f"\n{target},{label},")
    (folder / f"{job}.inp").write_text(text)
    proc = subprocess.run([str(executable), job], cwd=folder,
                          capture_output=True, text=True, check=False)
    if proc.returncode or "Job finished" not in proc.stdout:
        raise AssertionError(f"{job} failed\n{proc.stdout}\n{proc.stderr}")
    return displacements((folder / f"{job}.dat").read_text(errors="replace"))


def run_body(executable: Path, folder: Path, kind: str,
             centrifugal: bool) -> dict[int, list[float]]:
    load_name = "centrif" if centrifugal else "grav"
    job = f"{kind.lower()}_{load_name}"
    (folder / f"{job}.inp").write_text(body_deck(kind, centrifugal))
    proc = subprocess.run([str(executable), job], cwd=folder,
                          capture_output=True, text=True, check=False)
    if proc.returncode or "Job finished" not in proc.stdout:
        raise AssertionError(f"{job} failed\n{proc.stdout}\n{proc.stderr}")
    return displacements((folder / f"{job}.dat").read_text(errors="replace"))


def linear_pressure(executable: Path, folder: Path, kind: str) -> None:
    """A linear static step is proportional to the pressure, also when that is
    high enough for its load stiffness to matter (curved panel, clamped)."""
    n, lines, elements = 6, ["*NODE,NSET=N"], []
    for j in range(n + 1):
        for i in range(n + 1):
            a = math.pi / 2 * i / n
            lines.append(f"{(n + 1) * j + i + 1},{100. * j / n},{100. * math.sin(a):.12g},{100. * math.cos(a):.12g}")
    for j in range(n):
        for i in range(n):
            a = (n + 1) * j + i + 1
            q = (a, a + n + 1, a + n + 2, a + 1)
            elements += [q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"] + [f"{k + 1}," + ",".join(map(str, e)) for k, e in enumerate(elements)]
    lines += [f"*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={'MITC3+' if kind == 'S3' else 'MITC4+'}", "1.",
              "*MATERIAL,NAME=M", "*ELASTIC", "70000.,0.3", "*BOUNDARY"]
    lines += [f"{(n + 1) * j + i + 1},1,6" for j in range(n + 1) for i in range(n + 1) if i in (0, n) or j in (0, n)]
    centre, values = (n + 1) * (n // 2) + n // 2 + 1, []
    for pressure in (0.001, 10.0):
        job = f"{kind.lower()}_proportional"
        (folder / f"{job}.inp").write_text("\n".join(lines + ["*STEP", "*STATIC", "*DLOAD", f"E,P,{pressure}",
                                                              "*NODE PRINT,NSET=N", "U", "*END STEP", ""]))
        proc = subprocess.run([str(executable), job], cwd=folder, capture_output=True, text=True, check=False)
        if proc.returncode or "Job finished" not in proc.stdout:
            raise AssertionError(f"{job} failed\n{proc.stdout}\n{proc.stderr}")
        values.append(displacements((folder / f"{job}.dat").read_text(errors="replace"))[centre][2] / pressure)
    if abs(values[1] / values[0] - 1) > 1e-5:
        raise AssertionError(f"{kind} linear pressure response is not proportional: {values}")
    print(f"PASS {kind} linear static response is proportional to the pressure")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ccx", type=Path, required=True)
    args = parser.parse_args()
    exe = args.ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="mitc-dload-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            p = run(exe, folder, kind, "P", False)
            if run(exe, folder, kind, "P", False, "1") != p:
                raise AssertionError(f"{kind} P on an element number and on a set differ")
            p1 = run(exe, folder, kind, "P1", False)
            p2 = run(exe, folder, kind, "P2", False)
            if max(abs(row[2]) for row in p.values()) < 1.e-8:
                raise AssertionError(f"{kind} pressure response is zero")
            for node in p:
                for dof in range(6):
                    if abs(p[node][dof] - p1[node][dof]) > 1.e-10:
                        raise AssertionError(f"{kind} P and P1 differ")
                    if 2 <= dof <= 4 and abs(p[node][dof] + p2[node][dof]) > 1.e-10:
                        raise AssertionError(f"{kind} P2 did not reverse P")
            nl = run(exe, folder, kind, "P", True)
            if max(row[2] for row in nl.values()) <= 0.:
                raise AssertionError(f"{kind} NLGEOM pressure sign is incorrect")
            print(f"PASS {kind} P/P1/P2 signs and NLGEOM follower-load solve")
            linear_pressure(exe, folder, kind)
            gravity = run_body(exe, folder, kind, False)
            centrifugal = run_body(exe, folder, kind, True)
            if min(row[2] for row in gravity.values()) >= 0.:
                raise AssertionError(f"{kind} gravity direction is incorrect")
            if centrifugal[2][0] <= 0.:
                raise AssertionError(f"{kind} centrifugal force is not outward")
            print(f"PASS {kind} GRAV and CENTRIF body loads")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
