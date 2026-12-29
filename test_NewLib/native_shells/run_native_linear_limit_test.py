#!/usr/bin/env python3
"""Small-load NLGEOM must reproduce linear native-shell results in any units.

The transverse-shear strain of the nonlinear shells needs the thickness dual
factor 2/h. Without it the shear stiffness scales with h**2/4, which is only
correct for h=2 in the model's length unit, so the check covers several
thicknesses and both millimetres and metres, on slender and short cantilevers.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import tempfile
from pathlib import Path

STEEL = 2.1e11  # Pa
NU = 0.3


def deck(kind: str, nlgeom: bool, unit: float, length: float, thick: float,
         force: float) -> tuple[str, int]:
    """Cantilever in SI dimensions, written with `unit` length units per metre."""
    nx, ny, width = 12, 2, length / 6

    def node(i: int, j: int) -> int:
        return 1 + i + (nx + 1) * j

    out = ["*NODE,NSET=N"]
    out += [f"{node(i, j)},{length * unit * i / nx:.12g},"
            f"{width * unit * j / ny:.12g},0." for j in range(ny + 1)
            for i in range(nx + 1)]
    out.append(f"*ELEMENT,TYPE={kind},ELSET=E")
    label = 1
    for j in range(ny):
        for i in range(nx):
            q = (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1))
            for conn in ([q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]):
                out.append(",".join(map(str, (label, *conn))))
                label += 1
    form = "MITC4+" if kind == "S4" else "MITC3+"
    out += [f"*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={form}",
            f"{thick * unit:.12g}", "*MATERIAL,NAME=M", "*ELASTIC",
            f"{STEEL / unit**2:.12g},{NU}", "*BOUNDARY"]
    out += [f"{node(0, j)},1,6" for j in range(ny + 1)]
    out += ["*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC", "1.,1.",
            "*CLOAD"]
    out += [f"{node(nx, j)},3,{force * w:.12g}"
            for j, w in enumerate((0.25, 0.5, 0.25))]
    out += ["*NODE PRINT,NSET=N", "U", "*EL FILE,OUTPUT=2D", "S", "*END STEP", ""]
    return "\n".join(out), node(nx, 1)


def solve(exe: Path, folder: Path, job: str, text: str, tip: int) -> tuple[float, float]:
    """Tip deflection and largest transverse-shear stress magnitude."""
    (folder / f"{job}.inp").write_text(text)
    result = subprocess.run([str(exe), job], cwd=folder, capture_output=True,
                            text=True, check=False, timeout=300)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{job} failed (exit {result.returncode})\n"
                             f"{result.stdout[-1500:]}")
    row = next(l.split() for l in (folder / f"{job}.dat").read_text().splitlines()
               if re.match(rf"\s+{tip}\s", l))
    # Fixed-width FRD block, columns SXX SYY SZZ SXY SYZ SZX.
    block = (folder / f"{job}.frd").read_text().split(" -4  STRESS", 1)[1]
    block = block.split("\n -3", 1)[0]
    shear = max(abs(float(l[13 + 12 * k:25 + 12 * k]))
                for l in block.splitlines() if l.startswith(" -1")
                for k in (4, 5))
    return float(row[3]), shear


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-linear-limit-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            for length, thick in ((1.0, 0.01), (0.1, 0.01), (0.1, 0.0005)):
                # Tip load giving a deflection of about 1e-3 of the length.
                force = 1e-3 * STEEL * (length / 6) * thick**3 / (4 * length**2)
                for unit, name in ((1000.0, "mm"), (1.0, "m")):
                    values = []
                    for nlgeom in (False, True):
                        job = f"{kind}_{length:g}_{thick:g}_{name}_{int(nlgeom)}".replace(".", "p")
                        text, tip = deck(kind, nlgeom, unit, length, thick, force)
                        try:
                            values.append(solve(exe, folder, job, text, tip))
                        except AssertionError as error:
                            failures.append(str(error).splitlines()[0])
                            break
                    if len(values) != 2:
                        continue
                    # Linear S4 steps report no transverse shear stress (zero).
                    ratio = [b / a if a else 1.0 for a, b in zip(*values)]
                    ok = all(abs(r - 1.0) < 1e-3 for r in ratio)
                    print(f"{'PASS' if ok else 'FAIL'} {kind} L={length:g} m "
                          f"h={thick:g} m in {name}: NLGEOM/linear deflection "
                          f"{ratio[0]:.5f}, transverse shear stress "
                          + (f"{ratio[1]:.5f}" if values[0][1] else "not compared"))
                    if not ok:
                        failures.append(f"{kind} L={length:g} h={thick:g} {name}")
    if failures:
        raise SystemExit("FAILED: " + "; ".join(failures))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
