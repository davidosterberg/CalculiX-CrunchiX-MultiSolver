#!/usr/bin/env python3
"""Check MITC4+ stress stiffening and Coriolis whirl splitting."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


def stress_deck(force: float) -> str:
    return f"""*HEADING
MITC4+ tensile-preload stress-stiffened perturbation-frequency probe
*NODE,NSET=ALLNODES
1, 0., 0., 0.
2, 1., 0., 0.
3, 0., 1., 0.
4, 1., 1., 0.
*ELEMENT,TYPE=S4,ELSET=SHELL
1, 1, 2, 4, 3
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC4+
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000., 0.3
*DENSITY
2.
*BOUNDARY
ALLNODES, 3, 6, 0.
1, 1, 2, 0.
2, 2, 2, 0.
3, 1, 1, 0.
*STEP
*STATIC
1., 1., 1.e-6, 1.
*CLOAD
2, 1, {force:.12g}
*EL FILE
S
*END STEP
*STEP,PERTURBATION
*FREQUENCY
1
*EL FILE
S
*END STEP
"""


def coriolis_deck() -> str:
    return """*HEADING
MITC4+ symmetric two-coordinate rotor: analytical whirl split
*NODE,NSET=ALLNODES
1, 0., 0., 0.
2, 1., 0., 0.
3, 0., 1., 0.
4, 1., 1., 0.
*ELEMENT,TYPE=S4,ELSET=SHELL
1, 1, 2, 4, 3
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC4+
1.
*ELEMENT,TYPE=SPRING1,ELSET=SPRING_X
2, 2
*SPRING,ELSET=SPRING_X
1
1000.
*ELEMENT,TYPE=SPRING1,ELSET=SPRING_Y
3, 2
*SPRING,ELSET=SPRING_Y
2
1000.
*ELEMENT,TYPE=SPRING1,ELSET=SPRING_Z
4, 2
*SPRING,ELSET=SPRING_Z
3
1000000.
*MATERIAL,NAME=MAT
*ELASTIC
0.0001, 0.3
*DENSITY
1.
*BOUNDARY
ALLNODES, 4, 6, 0.
1, 1, 2, 0.
1, 3, 3, 0.
3, 1, 2, 0.
3, 3, 3, 0.
4, 1, 3, 0.
*STEP
*STATIC
1., 1., 1.e-6, 1.
*END STEP
*STEP,PERTURBATION
*FREQUENCY,STORAGE=YES
2
*END STEP
*STEP,PERTURBATION
*COMPLEX FREQUENCY,CORIOLIS
2
*DLOAD
SHELL, CENTRIF, 400., 0., 0., 0., 0., 0., 1.
*END STEP
"""


def run_case(executable: Path, folder: Path, job: str, deck: str) -> Path:
    (folder / f"{job}.inp").write_text(deck)
    result = subprocess.run(
        [str(executable), job], cwd=folder, capture_output=True, text=True
    )
    if result.returncode:
        raise RuntimeError(f"{job} failed:\n{result.stdout}\n{result.stderr}")
    dat = folder / f"{job}.dat"
    if not dat.is_file():
        raise RuntimeError(f"{job}: missing {dat.name}")
    return dat


def frequency_rows(text: str, step: int) -> list[tuple[int, float, float, float]]:
    marker = f"S T E P       {step}"
    start = text.find(marker)
    if start < 0:
        raise RuntimeError(f"step {step} frequency table not found")
    table = text.find("E I G E N V A L U E   O U T P U T", start)
    if table < 0:
        raise RuntimeError(f"step {step} eigenvalue heading not found")
    row_pattern = re.compile(
        r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+"
        r"([-+\d.Ee]+)(?:\s+[-+\d.Ee]+)?\s*$"
    )
    rows = []
    for line in text[table:].splitlines():
        match = row_pattern.match(line)
        if match:
            mode, a, b, c = match.groups()
            rows.append((int(mode), float(a), float(b), float(c)))
        elif rows:
            break
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-stress-corio-") as temp:
        work = Path(temp)
        base_dat = run_case(executable, work, "stress_base", stress_deck(0.0))
        loaded_dat = run_case(executable, work, "stress_loaded", stress_deck(1000.0))
        base_rows = frequency_rows(base_dat.read_text(errors="replace"), 2)
        loaded_rows = frequency_rows(loaded_dat.read_text(errors="replace"), 2)
        if not base_rows or not loaded_rows:
            raise RuntimeError("stress-stiffening probe did not return a mode")
        base_frequency = base_rows[0][3]
        loaded_frequency = loaded_rows[0][3]
        if loaded_frequency <= base_frequency * 1.001:
            raise AssertionError(
                f"tensile preload did not stiffen the mode: {base_frequency:.8g} "
                f"to {loaded_frequency:.8g} rad/time"
            )

        corio_dat = run_case(executable, work, "coriolis", coriolis_deck())
        corio_text = corio_dat.read_text(errors="replace")
        unspun_rows = frequency_rows(corio_text, 2)
        spun_rows = frequency_rows(corio_text, 3)
        if len(unspun_rows) < 2 or len(spun_rows) != 2:
            raise RuntimeError(
                f"expected two unspun and spun modes, got "
                f"{len(unspun_rows)} and {len(spun_rows)}"
            )
        omega0 = math.sqrt(unspun_rows[0][1])
        actual = [row[1] for row in spun_rows]
        spin = 20.0
        centre = math.sqrt(omega0 * omega0 + spin * spin)
        expected = [centre - spin, centre + spin]
        errors = [abs(a - e) / e for a, e in zip(actual, expected)]
        if max(errors) > 2e-4:
            raise AssertionError(
                f"Coriolis whirl split {actual} rad/time; expected {expected}"
            )

    print(
        "PASS MITC4+ tensile stress stiffening: "
        f"{base_frequency:.7g} -> {loaded_frequency:.7g} cycles/time"
    )
    print(
        "PASS MITC4+ analytical Coriolis whirl split: "
        f"{actual[0]:.7g}, {actual[1]:.7g} rad/time; "
        f"expected {expected[0]:.7g}, {expected[1]:.7g}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
