#!/usr/bin/env python3
"""Check native MITC4+ modal assembly, rigid modes, and density scaling."""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
FREQUENCY_ROW = re.compile(
    r"^\s*(\d+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)\s+([-+\d.Ee]+)"
)


def modal_deck(*, native: bool, density: float, modes: int, free: bool) -> str:
    cell = 300.0
    coords = [(cell * i, cell * j) for j in range(3) for i in range(3)]
    lines = ["*HEADING", "2x2 S4 transverse modal patch", "*NODE,NSET=ALLNODES"]
    lines.extend(
        f"{node},{x:.12g},{y:.12g},0."
        for node, (x, y) in enumerate(coords, 1)
    )
    lines.append("*ELEMENT,TYPE=S4,ELSET=SHELL")
    for j in range(2):
        for i in range(2):
            bl = j * 3 + i
            lines.append(f"{j * 2 + i + 1},{bl + 1},{bl + 2},{bl + 5},{bl + 4}")
    formulation = ",FORM=MITC4+" if native else ""
    lines.extend(
        [
            f"*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT{formulation}",
            "10.",
            "*MATERIAL,NAME=MAT",
            "*ELASTIC",
            "210000.,0.3",
            "*DENSITY",
            f"{density:.12g}",
        ]
    )
    if not free:
        lines.append("*BOUNDARY")
        for node, (x, _) in enumerate(coords, 1):
            # Retain only transverse translation and the two bending rotations;
            # clamp those three coordinates along the left edge.
            lines.extend((f"{node},1,2,0.", f"{node},6,6,0."))
            if x == 0.0:
                lines.append(f"{node},3,5,0.")
    lines.extend(("*STEP", "*FREQUENCY", str(modes), "*NODE FILE", "U", "*END STEP"))
    return "\n".join(lines) + "\n"


def read_frequencies(dat: str, expected: int) -> list[float]:
    start = dat.find("E I G E N V A L U E   O U T P U T")
    end = dat.find("P A R T I C I P A T I O N", start)
    if start < 0 or end < 0:
        raise AssertionError("modal frequency table is missing")
    frequencies = []
    for line in dat[start:end].splitlines():
        match = FREQUENCY_ROW.match(line)
        if match:
            # CalculiX columns: mode, eigenvalue, real rad/time, real
            # cycles/time, and imaginary rad/time.
            real = float(match.group(4))
            imaginary = float(match.group(5))
            if abs(imaginary) >= 1.e-1:
                raise AssertionError(f"unexpected imaginary frequency in modal table: {line}")
            frequencies.append(real)
    if len(frequencies) != expected:
        raise AssertionError(f"expected {expected} modes, parsed {len(frequencies)}")
    if not all(math.isfinite(value) for value in frequencies):
        raise AssertionError("modal frequencies contain a non-finite value")
    return frequencies


def read_modal_displacement_counts(frd: str) -> list[int]:
    counts: list[int] = []
    mode_count: int | None = None
    in_displacements = False
    for line in frd.splitlines():
        mode = re.match(r"^\s*1PMODE\s+(\d+)", line)
        if mode:
            mode_count = 0
            in_displacements = False
        elif mode_count is not None and re.match(r"^\s*-4\s+DISP\b", line):
            in_displacements = True
        elif mode_count is not None and line.strip() == "-3":
            counts.append(mode_count)
            mode_count = None
            in_displacements = False
        elif mode_count is not None and in_displacements and re.match(
            r"^\s*-1\s+\d+", line
        ):
            mode_count += 1
    return counts


def run_case(
    executable: Path,
    work: Path,
    name: str,
    deck: str,
    modes: int,
    expected_mode_nodes: int = 0,
) -> list[float]:
    (work / f"{name}.inp").write_text(deck)
    result = subprocess.run(
        [str(executable), name], cwd=work, capture_output=True, text=True, check=False
    )
    if result.returncode != 0 or "Job finished" not in result.stdout:
        raise AssertionError(
            f"{name}: CalculiX failed (exit {result.returncode})\n"
            f"{result.stdout}\n{result.stderr}"
        )
    frequencies = read_frequencies(
        (work / f"{name}.dat").read_text(errors="replace"), modes
    )
    if expected_mode_nodes:
        counts = read_modal_displacement_counts(
            (work / f"{name}.frd").read_text(errors="replace")
        )
        if len(counts) != modes or any(count != expected_mode_nodes for count in counts):
            raise AssertionError(
                f"{name}: expected {expected_mode_nodes} nodal displacement records "
                f"for each of {modes} modes; got {counts}"
            )
    return frequencies


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    density = 7.8e-9
    try:
        with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-modal-") as temp:
            work = Path(temp)
            expanded = run_case(
                executable,
                work,
                "expanded_s4_clamped",
                modal_deck(native=False, density=density, modes=12, free=False),
                12,
            )
            native = run_case(
                executable,
                work,
                "native_mitc4p_clamped",
                modal_deck(native=True, density=density, modes=12, free=False),
                12,
                expected_mode_nodes=9,
            )
            if any(value <= 0.0 for value in native):
                raise AssertionError("clamped native MITC4+ patch has a nonpositive mode")

            expanded_free = run_case(
                executable,
                work,
                "expanded_s4_free",
                modal_deck(native=False, density=density, modes=9, free=True),
                9,
            )
            free = run_case(
                executable,
                work,
                "native_mitc4p_free",
                modal_deck(native=True, density=density, modes=9, free=True),
                9,
            )
            doubled = run_case(
                executable,
                work,
                "native_mitc4p_free_double_density",
                modal_deck(native=True, density=2.0 * density, modes=9, free=True),
                9,
            )
    except AssertionError as error:
        print(f"FAIL {error}")
        return 1

    rigid_modes = sum(abs(value) < 1.e-3 for value in free)
    expanded_rigid_modes = sum(abs(value) < 1.e-3 for value in expanded_free)
    if rigid_modes != 6 or expanded_rigid_modes != 6:
        print(f"FAIL expected six near-zero rigid-body modes, found {rigid_modes}: {free}")
        return 1
    if free[6] <= 0.0 or doubled[6] <= 0.0:
        print("FAIL free native patch has no positive first elastic frequency")
        return 1

    ratio = doubled[6] / free[6]
    expected_ratio = 1.0 / math.sqrt(2.0)
    relative_error = abs(ratio - expected_ratio) / expected_ratio
    if relative_error > 1.e-4:
        print(
            "FAIL density scaling: doubling density should scale frequency by "
            f"1/sqrt(2); got {ratio:.9g}"
        )
        return 1

    mode_errors = [
        abs(free[mode] - expanded_free[mode]) / expanded_free[mode]
        for mode in range(6, 9)
    ]
    if max(mode_errors) > 1.e-3:
        print(
            "FAIL free-patch first three elastic frequencies differ from expanded S4 "
            f"by {max(mode_errors):.3%}"
        )
        return 1

    print("PASS native MITC4+ modal assembly: 12 clamped modes are positive")
    print("PASS native MITC4+ FRD: all 12 modes contain nodal displacement vectors")
    print(
        "  clamped-patch diagnostic, expanded S4 first six: "
        f"{expanded[:6]}"
    )
    print(f"  clamped-patch diagnostic, MITC4+ first six: {native[:6]}")
    print("PASS free patches: six near-zero rigid modes in both formulations")
    print(
        "PASS first three free-patch elastic frequencies: expanded S4="
        f"{expanded_free[6:9]}, MITC4+={free[6:9]}, "
        f"maximum difference={max(mode_errors):.3%}"
    )
    print(
        "PASS mass scaling: doubled density frequency ratio="
        f"{ratio:.9g} (expected {expected_ratio:.9g})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
