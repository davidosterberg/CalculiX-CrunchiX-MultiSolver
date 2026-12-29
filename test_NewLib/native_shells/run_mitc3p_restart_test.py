#!/usr/bin/env python3
"""Check the MITC3+ element state and S3/S4 results across a native restart."""

from __future__ import annotations

import argparse
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path


MODEL = """*NODE,NSET=ALLNODES
1,0,0,0.
2,1,0,0.
3,0,1,0.
4,1,1,0.
*ELEMENT,TYPE=S3,ELSET=SHELL
1,1,2,4
2,1,4,3
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC3+
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
2,1,6,0.
3,1,2,0.
4,1,2,0.
"""


def step(load: float, restart_write: bool) -> str:
    restart = "*RESTART,WRITE,FREQUENCY=1\n" if restart_write else ""
    return f"""*STEP,NLGEOM=YES
*STATIC
1.,1.,1.e-6,1.
*CLOAD
3,3,{load:g}
{restart}*END STEP
"""


def run(executable: Path, folder: Path, name: str, deck: str) -> None:
    (folder / f"{name}.inp").write_text(deck)
    result = subprocess.run([str(executable), name], cwd=folder,
                            capture_output=True, text=True, check=False)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{name} failed (exit {result.returncode})\n"
                             f"{result.stdout}\n{result.stderr}")


def shell_model(kind: str, form: str, composite: bool) -> str:
    connectivity = "1,1,2,3\n2,1,3,4" if kind == "S3" else "1,1,2,3,4"
    section = f"*SHELL SECTION,ELSET=E,FORM={form}"
    section += ",COMPOSITE\n0.02,,M\n0.03,,M" if composite else ",MATERIAL=M\n0.05"
    return f"""*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
*ELEMENT,TYPE={kind},ELSET=E
{connectivity}
*MATERIAL,NAME=M
*ELASTIC
210000.,0.3
{section}
*BOUNDARY
1,1,6
4,1,6
"""


def bending(load: float, nlgeom: str) -> str:
    return f"""*STEP{nlgeom}
*STATIC
1.,1.
*CLOAD
2,3,{load}
3,3,{load}
*NODE PRINT,NSET=ALLNODES
U
*RESTART,WRITE
*END STEP
"""


def tip(folder: Path, name: str) -> list[float]:
    rows = [line.split() for line in (folder / f"{name}.dat").read_text().splitlines()]
    return [float(v) for v in [r for r in rows if len(r) == 7 and r[0] == "2"][-1][1:]]


def changed_load(executable: Path, folder: Path) -> None:
    """The shell formulation is recovered from the .elstate file. Without it the
    shells had no equations and the displacements were zero without an error."""
    for kind, form, composite in (("S3", "MITC3+", False), ("S3", "MITC3+", True), ("S4", "MITC4+", False),
                                  ("S4", "MITC4+", True)):
        model = shell_model(kind, form, composite)
        for nlgeom in ("", ",NLGEOM"):
            name = f"{form}{' composite' if composite else ''}{nlgeom}"
            run(executable, folder, "whole", model + bending(1.0, nlgeom) + bending(3.0, nlgeom))
            run(executable, folder, "half", model + bending(1.0, nlgeom))
            shutil.copyfile(folder / "half.rout", folder / "rest.rin")
            shutil.copyfile(folder / "half.elstate", folder / "rest.elstate")
            run(executable, folder, "rest", "*RESTART,READ\n" + bending(3.0, nlgeom))
            whole, rest = tip(folder, "whole"), tip(folder, "rest")
            error = max(abs(a - b) for a, b in zip(whole, rest)) / abs(whole[2])
            if abs(whole[2]) < 1e-3 or error > 1e-5:
                raise AssertionError(f"{name} after restart: {rest}, uninterrupted: {whole}")
            print(f"PASS {name} restart with a changed load: deflection {rest[2]:.5f}, difference {error:.1e}")

    (folder / "rest.elstate").unlink()
    result = subprocess.run([str(executable), "rest"], cwd=folder, capture_output=True, text=True, check=False)
    if result.returncode == 0 or "<job>.elstate" not in result.stdout:
        raise AssertionError("a restart without the element state must stop with an explanation")
    print("PASS restart without the .elstate file stops with an explanation")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    executable = parser.parse_args().ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc3p-restart-") as temp:
        folder = Path(temp)
        run(executable, folder, "full", "*HEADING\nFull run\n" + MODEL +
            step(0.001, True) + step(0.001, True))
        full_state = (folder / "full.elstate").read_bytes()

        run(executable, folder, "split", "*HEADING\nSplit run\n" + MODEL +
            step(0.001, True))
        if not (folder / "split.elstate").is_file():
            raise AssertionError("the first segment did not write element state")
        shutil.copyfile(folder / "split.rout", folder / "split.rin")
        run(executable, folder, "split", "*RESTART,READ\n" + step(0.001, True))
        split_state = (folder / "split.elstate").read_bytes()

        if not split_state.startswith(b"CCXELST1"):
            raise AssertionError("MITC3+ state sidecar header is invalid")
        first_director = struct.unpack_from("=3d", split_state, 44)
        if abs(first_director[0]) + abs(first_director[1]) < 1.e-10:
            raise AssertionError("the test did not evolve the stored director")
        if split_state != full_state:
            raise AssertionError("split and uninterrupted committed states differ")
        changed_load(executable, folder)

    print("PASS MITC3+ restart: split and uninterrupted committed states match")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
