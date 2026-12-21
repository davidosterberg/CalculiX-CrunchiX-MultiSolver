#!/usr/bin/env python3
"""Run S4 membrane and infinitesimal rigid-motion regression probes."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = (
    "s4_membrane_patch",
    "s4_rigid_body_tilt",
    "s4_inplane_rigid_rotation",
    "s4_reaction_moments",
)
EXPANDED_SHELLS = {
    "S3": ((0, 0), (1, 0), (0, 1)),
    "S4R": ((0, 0), (1, 0), (1, 1), (0, 1)),
    "S6": ((0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)),
    "S8": ((0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)),
    "S8R": ((0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)),
}
ROW = re.compile(r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$")


def rows(section: str) -> dict[int, tuple[float, float, float]]:
    values = {}
    for line in section.splitlines():
        match = ROW.match(line)
        if match:
            node = int(match.group(1))
            values[node] = tuple(float(value) for value in match.groups()[1:])
    return values


def result_block(text: str, heading: str) -> dict[int, tuple[float, float, float]]:
    lines = text.splitlines()
    start = next((index + 1 for index, line in enumerate(lines) if heading in line), None)
    if start is None:
        raise AssertionError(f"missing {heading!r} output")
    found = {}
    for line in lines[start:]:
        match = ROW.match(line)
        if match:
            found[int(match.group(1))] = tuple(float(value) for value in match.groups()[1:])
        elif found:
            break
    return found


def check_close(actual, expected, tolerance: float, label: str) -> None:
    if actual.keys() != expected.keys():
        raise AssertionError(f"{label}: expected nodes {sorted(expected)}, got {sorted(actual)}")
    worst = max(
        (abs(actual[node][i] - expected[node][i]) for node in expected for i in range(3)),
        default=0.0,
    )
    if not math.isfinite(worst) or worst > tolerance:
        raise AssertionError(f"{label}: maximum component error {worst:.6g} exceeds {tolerance:g}")


def expanded_shell_deck(element_type: str, coordinates) -> str:
    nodes = "\n".join(
        f"{node}, {x}, {y}, 0." for node, (x, y) in enumerate(coordinates, start=1)
    )
    connectivity = ", ".join(str(node) for node in range(1, len(coordinates) + 1))
    boundaries = []
    for node in range(1, len(coordinates) + 1):
        displacement = "0.05" if node == 3 else "0."
        boundaries.extend(
            (
                f"{node}, 1, 3, {displacement}",
                f"{node}, 4, 4, 0.01",
                f"{node}, 5, 5, -0.02",
                f"{node}, 6, 6, 0.",
            )
        )
    return (
        f"*HEADING\nExpanded {element_type} reaction-moment probe\n"
        "*NODE,NSET=ALLNODES\n"
        f"{nodes}\n*ELEMENT,TYPE={element_type},ELSET=SHELL\n"
        f"1, {connectivity}\n*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT\n"
        "0.1\n*MATERIAL,NAME=MAT\n*ELASTIC\n210000., 0.3\n"
        "*STEP\n*STATIC\n1., 1., 1.e-6, 1.\n*BOUNDARY\n"
        + "\n".join(boundaries)
        + "\n*NODE PRINT,NSET=ALLNODES\nRF,RM\n*END STEP\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    expected_membrane = {
        1: (-11.5384615, -3.4615385, 0.0),
        2: (11.5384615, -3.4615385, 0.0),
        3: (11.5384615, 3.4615385, 0.0),
        4: (-11.5384615, 3.4615385, 0.0),
    }
    with tempfile.TemporaryDirectory(prefix="ccx-s4-regression-") as temp:
        work = Path(temp)
        outputs = {}
        for case in CASES:
            shutil.copyfile(HERE / f"{case}.inp", work / f"{case}.inp")
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                raise AssertionError(
                    f"{case}: solver failed (exit {result.returncode})\n"
                    f"{result.stdout}\n{result.stderr}"
                )
            dat = work / f"{case}.dat"
            if not dat.is_file() or dat.stat().st_size == 0:
                raise AssertionError(f"{case}: missing or empty .dat output")
            outputs[case] = dat.read_text(errors="replace")

        for element_type, coordinates in EXPANDED_SHELLS.items():
            job = f"expanded_{element_type.lower()}"
            (work / f"{job}.inp").write_text(expanded_shell_deck(element_type, coordinates))
            result = subprocess.run(
                [str(executable), job], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                raise AssertionError(f"{element_type}: solver failed\n{result.stdout}\n{result.stderr}")
            outputs[job] = (work / f"{job}.dat").read_text(errors="replace")

    membrane_rf = result_block(outputs["s4_membrane_patch"], "forces (")
    check_close(membrane_rf, expected_membrane, 2.e-5, "membrane-patch reactions")
    print("PASS s4_membrane_patch: nodal reactions match plane-stress constant-strain reference")

    zero_rf = {node: (0.0, 0.0, 0.0) for node in range(1, 5)}
    for case in ("s4_rigid_body_tilt", "s4_inplane_rigid_rotation"):
        reactions = result_block(outputs[case], "forces (")
        check_close(reactions, zero_rf, 1.e-8, f"{case} reactions")
        print(f"PASS {case}: maximum rigid-motion reaction is within tolerance")

    expected_moments = {
        1: (0.0, 20.19231, 0.0),
        2: (-20.19231, 20.19231, 0.0),
        3: (-20.19231, 40.38462, 0.0),
        4: (0.0, 40.38462, 0.0),
    }
    moments = result_block(outputs["s4_reaction_moments"], "moments (")
    check_close(moments, expected_moments, 2.e-4, "S4 through-thickness reaction moments")
    print("PASS s4_reaction_moments: through-thickness force couples map to shell-node RM")
    for element_type in EXPANDED_SHELLS:
        job = f"expanded_{element_type.lower()}"
        moments = result_block(outputs[job], "moments (")
        maximum = max(abs(value) for vector in moments.values() for value in vector)
        if len(moments) != len(EXPANDED_SHELLS[element_type]) or maximum < 1.e-8:
            raise AssertionError(f"{element_type}: missing or zero mapped RM output")
        print(f"PASS {element_type}: expanded-solid force couples produce nodal RM")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
