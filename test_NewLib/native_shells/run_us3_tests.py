#!/usr/bin/env python3
"""Run small native US3 DOF regression probes against a CalculiX executable."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
DISPLACEMENT_CASES = {
    "us3_transverse_dof": (3, 3, 2.971429e-4),
    "us3_rotation_dof": (3, 5, 5.253999e-3),
}
PATCH_REACTIONS = {
    1: (-11.53846, -3.461538, 0.0),
    2: (11.53846, 0.0, 0.0),
    3: (0.0, 3.461538, 0.0),
}
BODY_FORCE_DISPLACEMENTS = {
    "us3_gravity": (3, 3, -1),
    "us3_centrifugal": (3, 1, 1),
}


def read_node_values(dat_file: Path, node: int, count: int) -> tuple[float, ...]:
    pattern = re.compile(
        rf"^\s*{node}\s+" + r"\s+".join([r"([-+\d.Ee]+)"] * count) + r"\s*$", re.M
    )
    match = pattern.search(dat_file.read_text(errors="replace"))
    if not match:
        raise RuntimeError(f"node {node} result record not found in {dat_file}")
    return tuple(float(match.group(i)) for i in range(1, count + 1))


def read_first_frequency(dat_file: Path) -> float:
    text = dat_file.read_text(errors="replace")
    heading = text.find("E I G E N V A L U E   O U T P U T")
    if heading < 0:
        raise RuntimeError(f"frequency table not found in {dat_file}")
    match = re.search(
        r"^\s*1\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)",
        text[heading:], re.M
    )
    if not match:
        raise RuntimeError(f"first frequency not found in {dat_file}")
    frequency = float(match.group(3))
    if not math.isfinite(frequency) or frequency <= 0.0:
        raise RuntimeError(f"invalid first frequency {frequency} in {dat_file}")
    return frequency


def read_first_dynamic_displacement(dat_file: Path, node: int, dof: int) -> float:
    text = dat_file.read_text(errors="replace")
    step = text.find("S T E P       3")
    if step < 0:
        raise RuntimeError(f"steady-state step not found in {dat_file}")
    section = text[step:]
    table = re.search(r"displacements \(v\(i\),i=1\.\.ndof\).*?\n", section)
    if not table:
        raise RuntimeError(f"steady-state displacement table not found in {dat_file}")
    rows = section[table.end():].splitlines()
    for row in rows:
        match = re.match(r"^\s*(\d+)\s+([-+\d.Ee]+)(?:\s+([-+\d.Ee]+)){5}", row)
        if match and int(match.group(1)) == node:
            values = re.findall(r"[-+\d.Ee]+", row)[1:]
            return float(values[dof - 1])
    raise RuntimeError(f"node {node} displacement not found in {dat_file}")


def read_complex_angular_frequencies(dat_file: Path, step_number: int) -> list[float]:
    text = dat_file.read_text(errors="replace")
    step_heading = f"S T E P       {step_number}"
    step = text.find(step_heading)
    if step < 0:
        raise RuntimeError(f"complex-frequency step not found in {dat_file}")
    rows = re.findall(
        r"^\s*\d+\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s*$",
        text[step:], re.M
    )
    values = [float(row[0]) for row in rows[:2]]
    if len(values) != 2 or any(not math.isfinite(value) or value <= 0.0
                               for value in values):
        raise RuntimeError(f"two positive complex frequencies not found in {dat_file}")
    return values


def set_penalty(deck: Path, penalty: float) -> None:
    lines = deck.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("*USER SECTION"):
            lines[index] = line.replace("CONSTANTS=1", "CONSTANTS=2")
            lines[index + 1] = f"0.1,{penalty:.12g}"
            break
    else:
        raise RuntimeError(f"missing *USER SECTION in {deck.name}")
    deck.write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    parser.add_argument("--penalty", type=float, default=None,
                        help="optional US3 dimensionless null-mode penalty factor")
    args = parser.parse_args()
    if args.penalty is not None and args.penalty < 0.0:
        parser.error("--penalty must be nonnegative")
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    failures = []
    with tempfile.TemporaryDirectory(prefix="ccx-us3-") as temp:
        work = Path(temp)
        for case, (node, component, expected) in DISPLACEMENT_CASES.items():
            (work / f"{case}.inp").write_bytes((HERE / f"{case}.inp").read_bytes())
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                failures.append(f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}")
                continue
            dat_file = work / f"{case}.dat"
            if not dat_file.is_file():
                failures.append(f"{case}: CalculiX did not produce {dat_file.name}")
                continue
            value = read_node_values(dat_file, node, 6)[component - 1]
            tolerance = max(abs(expected) * 2e-5, 1e-10)
            if abs(value - expected) > tolerance:
                failures.append(
                    f"{case}: node {node} U{component}={value:.9g}; "
                    f"expected {expected:.9g} +/- {tolerance:.2g}"
                )
            else:
                print(f"PASS {case}: node {node} U{component}={value:.9g}")

        for case in (
            "us3_membrane_patch",
            "us3_rigid_body_motion",
            "us3_inplane_rigid_rotation",
        ):
            deck = work / f"{case}.inp"
            deck.write_bytes((HERE / f"{case}.inp").read_bytes())
            if args.penalty is not None:
                set_penalty(deck, args.penalty)
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                failures.append(f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}")
                continue
            dat_file = work / f"{case}.dat"
            if not dat_file.is_file():
                failures.append(f"{case}: CalculiX did not produce {dat_file.name}")
                continue
            try:
                if case == "us3_membrane_patch":
                    passed = True
                    for node, expected in PATCH_REACTIONS.items():
                        actual = read_node_values(dat_file, node, 3)
                        tolerance = 3e-5
                        if any(abs(a - e) > tolerance for a, e in zip(actual, expected)):
                            failures.append(f"{case}: node {node} RF={actual}; expected {expected}")
                            passed = False
                    if passed:
                        print("PASS us3_membrane_patch: nodal reactions match constant-strain solution")
                else:
                    reactions = [read_node_values(dat_file, node, 3) for node in range(1, 4)]
                    maximum = max(abs(value) for row in reactions for value in row)
                    if maximum > 1e-8:
                        failures.append(f"{case}: maximum rigid-motion reaction {maximum:.9g} exceeds 1e-8")
                    else:
                        print(f"PASS {case}: maximum reaction={maximum:.3g}")
            except RuntimeError as error:
                failures.append(f"{case}: {error}")

        for case, (node, component, sign) in BODY_FORCE_DISPLACEMENTS.items():
            deck = work / f"{case}.inp"
            deck.write_bytes((HERE / f"{case}.inp").read_bytes())
            result = subprocess.run(
                [str(executable), case], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                failures.append(f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}")
                continue
            dat_file = work / f"{case}.dat"
            if not dat_file.is_file():
                failures.append(f"{case}: CalculiX did not produce {dat_file.name}")
                continue
            try:
                values = read_node_values(dat_file, node, 6)
                displacement = values[component - 1]
                if sign * displacement <= 1e-10:
                    failures.append(
                        f"{case}: node {node} U{component}={displacement:.9g}; "
                        f"expected a displacement with sign {sign:+d}"
                    )
                else:
                    print(f"PASS {case}: node {node} U{component}={displacement:.9g}")
            except RuntimeError as error:
                failures.append(f"{case}: {error}")

        frequencies = {}
        frequency_cases = (
            "us3_centrifugal_perturbation",
            "us3_stress_stiffened_perturbation",
        )
        for case in frequency_cases:
            deck = work / f"{case}.inp"
            deck.write_bytes((HERE / f"{case}.inp").read_bytes())
            result = subprocess.run(
                [str(executable), case], cwd=work,
                capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                failures.append(
                    f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}"
                )
                continue
            dat_file = work / f"{case}.dat"
            if not dat_file.is_file():
                failures.append(f"{case}: CalculiX did not produce {dat_file.name}")
                continue
            try:
                frequencies[case] = read_first_frequency(dat_file)
                print(f"PASS {case}: first frequency={frequencies[case]:.9g}")
            except RuntimeError as error:
                failures.append(f"{case}: {error}")

        if "us3_stress_stiffened_perturbation" in frequencies:
            base_case = "us3_stress_stiffened_perturbation_base"
            deck = work / f"{base_case}.inp"
            base_text = (HERE / "us3_stress_stiffened_perturbation.inp").read_text()
            deck.write_text(base_text.replace("2, 1, 1000.", "2, 1, 0."))
            result = subprocess.run(
                [str(executable), base_case], cwd=work,
                capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                failures.append(
                    f"{base_case}: CalculiX exited {result.returncode}\n"
                    f"{result.stdout}\n{result.stderr}"
                )
            else:
                try:
                    base_frequency = read_first_frequency(work / f"{base_case}.dat")
                    loaded_frequency = frequencies["us3_stress_stiffened_perturbation"]
                    if loaded_frequency <= base_frequency * 1.001:
                        failures.append(
                            f"stress stiffening: loaded frequency {loaded_frequency:.9g} "
                            f"did not exceed unloaded frequency {base_frequency:.9g}"
                        )
                    else:
                        print(
                            "PASS US3 tensile stress stiffening: "
                            f"{base_frequency:.9g} -> {loaded_frequency:.9g} Hz"
                        )
                except RuntimeError as error:
                    failures.append(f"{base_case}: {error}")

        case = "us3_coriolis_whirl_split"
        deck = work / f"{case}.inp"
        deck.write_bytes((HERE / f"{case}.inp").read_bytes())
        result = subprocess.run(
            [str(executable), case], cwd=work,
            capture_output=True, text=True, check=False
        )
        if result.returncode != 0:
            failures.append(
                f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}"
            )
        else:
            try:
                actual = read_complex_angular_frequencies(work / f"{case}.dat", 3)
                area, density, thickness = 0.5, 1.0, 1.0
                nodal_mass = density * thickness * area / 6.0
                spring_stiffness, spin_speed = 1000.0, 20.0
                zero_spin_frequency = math.sqrt(spring_stiffness / nodal_mass)
                centre = math.sqrt(zero_spin_frequency ** 2 + spin_speed ** 2)
                expected = [centre - spin_speed, centre + spin_speed]
                errors = [abs(a - e) / e for a, e in zip(actual, expected)]
                if max(errors) > 2e-4:
                    failures.append(
                        "US3 whirl split: calculated angular frequencies "
                        f"{actual} rad/time; expected {expected}"
                    )
                else:
                    print(
                        "PASS US3 analytical whirl split: "
                        f"{actual[0]:.7g}, {actual[1]:.7g} rad/time; "
                        f"expected {expected[0]:.7g}, {expected[1]:.7g}"
                    )
            except RuntimeError as error:
                failures.append(f"{case}: {error}")

        case = "us3_coriolis_steady_state"
        deck = work / f"{case}.inp"
        deck.write_bytes((HERE / f"{case}.inp").read_bytes())
        result = subprocess.run(
            [str(executable), case], cwd=work,
            capture_output=True, text=True, check=False
        )
        if result.returncode != 0:
            failures.append(
                f"{case}: CalculiX exited {result.returncode}\n{result.stdout}\n{result.stderr}"
            )
        else:
            spin_dat = work / f"{case}.dat"
            no_spin_case = f"{case}_no_spin"
            no_spin_deck = work / f"{no_spin_case}.inp"
            body_load = "SHELL, CENTRIF, 1000000., 0., 0., 0., 0., 0., 1.\n"
            no_spin_deck.write_text(
                (HERE / f"{case}.inp").read_text().replace(body_load, "")
            )
            no_spin_result = subprocess.run(
                [str(executable), no_spin_case], cwd=work,
                capture_output=True, text=True, check=False
            )
            if no_spin_result.returncode != 0:
                failures.append(
                    f"{no_spin_case}: CalculiX exited {no_spin_result.returncode}\n"
                    f"{no_spin_result.stdout}\n{no_spin_result.stderr}"
                )
            else:
                try:
                    spin_u = read_first_dynamic_displacement(spin_dat, 2, 1)
                    no_spin_u = read_first_dynamic_displacement(
                        work / f"{no_spin_case}.dat", 2, 1
                    )
                    relative_change = abs(spin_u - no_spin_u) / abs(no_spin_u)
                    if relative_change < 0.05:
                        failures.append(
                            f"Coriolis response: U1(node 2) changed only "
                            f"{relative_change:.3%} with spin"
                        )
                    else:
                        print(
                            "PASS US3 Coriolis response: U1(node 2) "
                            f"{no_spin_u:.9g} -> {spin_u:.9g} "
                            f"({relative_change:.1%} change)"
                        )
                except RuntimeError as error:
                    failures.append(f"{case}: {error}")

    if failures:
        for failure in failures:
            print(f"FAIL {failure}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
