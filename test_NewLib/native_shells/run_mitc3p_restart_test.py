#!/usr/bin/env python3
"""Check MITC3+ element-state persistence across a native restart."""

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

    print("PASS MITC3+ restart: split and uninterrupted committed states match")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
