#!/usr/bin/env python3
"""Check native S4 against analytical extension and shear patch solutions."""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASE = "mitc4p_native_s4_patch"
FLOAT = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?"


def field_values(frd: str, step: int, field: str) -> dict[int, list[float]]:
    blocks = re.split(r"(?=^\s*1PSTEP\s)", frd, flags=re.MULTILINE)
    target_step = step + 1
    block = None
    for candidate in blocks:
        header = re.search(
            r"^\s*1PSTEP\s+\d+\s+\d+\s+(\d+)", candidate, re.MULTILINE
        )
        if header and int(header.group(1)) == target_step and re.search(
            rf"^\s*-4\s+{field}\b", candidate, re.MULTILINE
        ):
            block = candidate
            break
    if block is None:
        raise AssertionError(f"FRD analysis step {target_step} is missing {field}")
    match = re.search(rf"^\s*-4\s+{field}\b.*$", block, re.MULTILINE)
    assert match is not None
    data = block[match.end():].split(" -3", 1)[0]
    values = {}
    for node, row in re.findall(r"^\s*-1\s+(\d+)(.*)$", data, re.MULTILINE):
        values[int(node)] = [float(value) for value in re.findall(FLOAT, row)]
    if set(values) != {1, 2, 3, 4}:
        raise AssertionError(f"FRD step {step + 1} {field} does not contain all shell nodes: {values}")
    return values


def close(actual: float, expected: float, tolerance: float, description: str) -> None:
    if abs(actual - expected) > tolerance:
        raise AssertionError(
            f"{description}: got {actual:.9g}, expected {expected:.9g} "
            f"(tolerance {tolerance:g})"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-analytical-s4-") as temp:
        work = Path(temp)
        native_input = (HERE / f"{CASE}.inp").read_text()
        outputs: dict[str, str] = {}
        frds: dict[str, str] = {}
        for job, deck in (
            (CASE, native_input),
            ("legacy_s4_reference", native_input.replace(",FORMULATION=MITC4+", "")),
        ):
            (work / f"{job}.inp").write_text(deck)
            result = subprocess.run(
                [str(executable), job], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                raise AssertionError(
                    f"{job} solver run failed (exit {result.returncode})\n"
                    f"{result.stdout}\n{result.stderr}"
                )
            outputs[job] = result.stdout
            frds[job] = (work / f"{job}.frd").read_text(errors="replace")

        if not re.search(r"degrees of freedom per node:\s+6", outputs[CASE]):
            raise AssertionError("native S4 did not activate six degrees of freedom per node")
        for job, frd in frds.items():
            if not re.search(r"^\s*-1\s+1\s+9\s+0\s+1\s*$", frd, re.MULTILINE):
                raise AssertionError(f"{job}: expected direct four-node shell FRD topology")
            if not re.search(r"^\s*-2\s+1\s+2\s+3\s+4\s*$", frd, re.MULTILINE):
                raise AssertionError(f"{job}: expected the original four-node connectivity")
            if len(re.findall(r"^\s*1PSTEP\s", frd, re.MULTILINE)) != 10:
                raise AssertionError(f"{job}: expected five output fields in each of two steps")

        # Step 1: a symmetric pair of x forces generates uniform extension.
        # Total force=100 N, area=0.1 mm^2, so sigma_x=1000 MPa.
        # Plane stress gives eps_x=0.004333333 and sigma_y=300 MPa.
        # Step 2: the load turns to y; free drill rotation follows gamma/2.
        # Total shear force=100 N gives tau_xy=1000 MPa and gamma_xy=0.012381.
        for job, frd in frds.items():
            step1_disp = field_values(frd, 0, "DISP")
            step1_stress = field_values(frd, 0, "STRESS")
            step1_strain = field_values(frd, 0, "TOSTRAIN")
            step2_disp = field_values(frd, 1, "DISP")
            step2_stress = field_values(frd, 1, "STRESS")
            step2_strain = field_values(frd, 1, "TOSTRAIN")
            step1_force = field_values(frd, 0, "FORC")
            step2_force = field_values(frd, 1, "FORC")

            for node in (2, 3):
                close(step1_disp[node][0], 4.333333e-3, 2.e-8, f"{job} step 1 node {node} U1")
                close(step1_stress[node][0], 1000.0, 0.1, f"{job} step 1 node {node} SXX")
                close(step1_stress[node][1], 300.0, 0.1, f"{job} step 1 node {node} SYY")
                close(step1_strain[node][0], 4.333333e-3, 5.e-7, f"{job} step 1 node {node} EXX")
                close(step1_strain[node][2], -1.857143e-3, 2.e-7, f"{job} step 1 node {node} EZZ")
                close(step1_force[node][0], 50.0, 0.1, f"{job} step 1 node {node} FX")

                close(step2_disp[node][1], 1.238095e-2, 1.e-7, f"{job} step 2 node {node} U2")
                if job == CASE:
                    close(step2_disp[node][5], 6.190476e-3, 5.e-8,
                          f"{job} step 2 node {node} free drilling rotation")
                close(step2_stress[node][3], 1000.0, 0.1, f"{job} step 2 node {node} SXY")
                close(step2_strain[node][3], 6.190476e-3, 5.e-7, f"{job} step 2 node {node} EXY tensor")
                close(step2_force[node][1], 50.0, 0.1, f"{job} step 2 node {node} FY")

            for node in (1, 4):
                close(step1_force[node][0], -50.0, 0.1, f"{job} step 1 support node {node} FX")
                close(step2_force[node][1], -50.0, 0.1, f"{job} step 2 support node {node} FY")

        print("PASS two-step analytical native/default S4 patch")
        print("  step 1 uniform extension: U1=0.00433333 mm, SXX=1000 MPa, SYY=300 MPa")
        print("  step 2 uniform shear: U2=0.0123810 mm, SXY=1000 MPa")
        print("  DISP/FORC/STRESS/TOSTRAIN records are present at all four shell nodes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
