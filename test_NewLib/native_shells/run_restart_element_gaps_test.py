#!/usr/bin/env python3
"""Check a restart of models with gaps in the element numbering.

The label of an unused element number was taken for a native S4 shell. Models
without native shells then stopped because of a missing .elstate file, and
models with native shells stopped although the file was there.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path

from run_mitc3p_restart_test import bending, run, tip


NODES = """*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
"""
MATERIAL = """*MATERIAL,NAME=M
*ELASTIC
210000.,0.3
"""
CLAMPED = """*BOUNDARY
1,1,6
4,1,6
"""

SOLID = NODES + """5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
*ELEMENT,TYPE=C3D8,ELSET=E
5,1,2,3,4,5,6,7,8
""" + MATERIAL + """*SOLID SECTION,ELSET=E,MATERIAL=M
*BOUNDARY
1,1,3
4,1,3
5,1,3
8,1,3
"""

BEAM = """*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,0.5,0.,0.
*ELEMENT,TYPE=B32,ELSET=E
5,1,3,2
""" + MATERIAL + """*BEAM SECTION,ELSET=E,MATERIAL=M,SECTION=CIRC
0.1
0.,0.,1.
*BOUNDARY
1,1,6
"""


def shell(kind: str, elements: str, form: str = "") -> str:
    return (NODES + f"*ELEMENT,TYPE={kind},ELSET=E\n{elements}\n" + MATERIAL +
            f"*SHELL SECTION,ELSET=E,MATERIAL=M{form}\n0.05\n" + CLAMPED)


# name, model, native shells
MODELS = (
    ("C3D8", SOLID, False),
    ("B32", BEAM, False),
    ("S4R expanded into a solid", shell("S4R", "5,1,2,3,4"), False),
    ("S3 MITC3+", shell("S3", "3,1,2,3\n7,1,3,4", ",FORM=MITC3+"), True),
    ("S4 MITC4+", shell("S4", "5,1,2,3,4", ",FORM=MITC4+"), True),
)


def load(value: float, nlgeom: str, model: str) -> str:
    step = bending(value, nlgeom)
    # node 3 is the midside node of the beam
    return step.replace(f"3,3,{value}\n", "") if model is BEAM else step


def deflection(folder: Path, name: str) -> float:
    """The z-displacement of node 2; solids have three printed components."""
    if any(len(line.split()) == 7 for line in (folder / f"{name}.dat").read_text().splitlines()):
        return tip(folder, name)[2]
    rows = [line.split() for line in (folder / f"{name}.dat").read_text().splitlines()]
    return float([r for r in rows if len(r) == 4 and r[0] == "2"][-1][3])


def check(executable: Path, root: Path, name: str, model: str, native: bool, nlgeom: str) -> None:
    with tempfile.TemporaryDirectory(dir=root) as temp:
        folder = Path(temp)
        run(executable, folder, "whole", model + load(1.0, nlgeom, model) + load(3.0, nlgeom, model))
        run(executable, folder, "half", model + load(1.0, nlgeom, model))
        if (folder / "half.elstate").is_file() != native:
            raise AssertionError(f"{name}: .elstate must be written for native shells only")
        shutil.copyfile(folder / "half.rout", folder / "rest.rin")
        restart = "*RESTART,READ\n" + load(3.0, nlgeom, model)
        if native:
            (folder / "rest.inp").write_text(restart)
            result = subprocess.run([str(executable), "rest"], cwd=folder, capture_output=True, text=True, check=False)
            if result.returncode == 0 or "<job>.elstate" not in result.stdout:
                raise AssertionError(f"{name}: a restart without .elstate must stop with an explanation")
            shutil.copyfile(folder / "half.elstate", folder / "rest.elstate")
        run(executable, folder, "rest", restart)
        whole, rest = deflection(folder, "whole"), deflection(folder, "rest")
        if abs(whole) < 1e-6 or abs(whole - rest) > 1e-5 * abs(whole):
            raise AssertionError(f"{name}{nlgeom} after restart: {rest}, uninterrupted: {whole}")
        print(f"PASS {name}{nlgeom}: deflection {rest:.5e} after restart, {whole:.5e} uninterrupted")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    executable = parser.parse_args().ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = 0
    with tempfile.TemporaryDirectory(prefix="ccx-restart-gaps-") as temp:
        for name, model, native in MODELS:
            for nlgeom in ("", ",NLGEOM"):
                try:
                    check(executable, Path(temp), name, model, native, nlgeom)
                except AssertionError as error:
                    failures += 1
                    print(f"FAIL {name}{nlgeom}: {error}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
