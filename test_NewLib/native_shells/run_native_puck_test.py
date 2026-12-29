#!/usr/bin/env python3
"""Check the utilization ratio UR of Puck (*FAIL STRESS) on native S3 and S4 shells.

The ratios of the solver are compared with an independent evaluation of the
ply stresses it prints:

* a published worked example (inter-fibre failure in mode B, 0.5643);
* many plies in stretch and shear, partly with bending, against the plane-stress formulas of
  Puck and Schuermann (1998) for modes A, B and C, with the weakening by the
  fibre stress after VDI 2014 Part 3; all failure modes occur;
* a short beam with interlaminar shear against a fine search over all planes;
* the load divided by the ratio gives a ratio of one;
* URMAX in the VTU file, plies without strengths, restart, input errors.
"""

from __future__ import annotations

import argparse
import math
import tempfile
from pathlib import Path

from run_native_lamina_test import PLY, Vector, check, grid, run, solve
from run_native_laminate_test import CORNERS, deck, layer_rows, read_vtu

CARBON = (1500.0, 1200.0, 50.0, 200.0, 80.0, 0.35, 0.30)
MODES = ("PUCK_FT", "PUCK_FC", "PUCK_A", "PUCK_B", "PUCK_C")


def weaken(fibre: float, matrix: float) -> float:
    """Bisection for the scale at which the weakened matrix fails."""
    if matrix <= 0.0 or fibre <= 0.5 * matrix:
        return matrix

    def strength(r: float) -> float:
        if r <= 0.5:
            return 1.0
        return math.sqrt(max(0.0, 1 - 0.75 * ((min(r, 1.0) - 0.5) / 0.5) ** 2))

    low, high = 0.0, 1.0 / matrix
    for _ in range(80):
        mid = (low + high) / 2
        low, high = (mid, high) if mid * matrix < strength(mid * fibre) else (low, mid)
    return 1.0 / low


def fibre_ratio(s1: float, x: tuple[float, ...]) -> tuple[float, str]:
    return (s1 / x[0], "PUCK_FT") if s1 >= 0 else (-s1 / x[1], "PUCK_FC")


def plane_stress(s: Vector, x: tuple[float, ...]) -> tuple[float, float, str]:
    """Closed form for s13=s23=0."""
    _, _, yt, yc, sh, pt, pc = x
    s2, t = s[1], abs(s[2])
    fibre, mode = fibre_ratio(s[0], x)
    ra = sh / (2 * pc) * (math.sqrt(1 + 2 * pc * yc / sh) - 1)
    pp = pc * ra / sh
    if s2 >= 0:
        matrix, name = math.sqrt((t / sh) ** 2 + (1 - pt * yt / sh) ** 2 * (s2 / yt) ** 2) + pt * s2 / sh, "PUCK_A"
    elif -s2 * sh * math.sqrt(1 + 2 * pp) <= ra * t:
        matrix, name = (math.sqrt(t * t + (pc * s2) ** 2) + pc * s2) / sh, "PUCK_B"
    else:
        matrix, name = ((t / (2 * (1 + pp) * sh)) ** 2 + (s2 / yc) ** 2) * yc / -s2, "PUCK_C"
    matrix = weaken(fibre, matrix)
    return fibre, matrix, name if matrix > fibre else mode


def all_planes(s: Vector, x: tuple[float, ...]) -> tuple[float, float]:
    """Search over the fracture plane in steps of 0.05 degrees."""
    _, _, yt, yc, sh, pt, pc = x
    ra = sh / (2 * pc) * (math.sqrt(1 + 2 * pc * yc / sh) - 1)
    pp = pc * ra / sh
    worst = 0.0
    for k in range(-1800, 1800):
        c, d = math.cos(math.radians(k / 20)), math.sin(math.radians(k / 20))
        sn, tt, tl = s[1] * c * c + 2 * s[4] * c * d, -s[1] * c * d + s[4] * (c * c - d * d), s[3] * d + s[2] * c
        psi = math.atan2(tl, tt)
        slope = pp / ra * math.cos(psi) ** 2 + (pt if sn >= 0 else pc) / sh * math.sin(psi) ** 2
        if sn >= 0:
            f = math.sqrt(((1 / yt - slope) * sn) ** 2 + (tt / ra) ** 2 + (tl / sh) ** 2) + slope * sn
        else:
            f = math.sqrt((tt / ra) ** 2 + (tl / sh) ** 2 + (slope * sn) ** 2) + slope * sn
        worst = max(worst, f)
    fibre = fibre_ratio(s[0], x)[0]
    return fibre, weaken(fibre, worst)


def strengths(lines: list[str], x: tuple[float, ...], card: list[str]) -> list[str]:
    """Add the strengths to material PLY; HEAVY stays without."""
    k = lines.index("*MATERIAL,NAME=PLY") + 1
    return lines[:k] + [card[0], ",".join(f"{v}" for v in x[:5])] + card[1:] + lines[k:]


def ur_rows(dat: str) -> dict[tuple[int, int], tuple[Vector, str]]:
    rows = {}
    for line in dat[dat.rindex(" utilization ratio"):].splitlines()[2:]:
        f = line.split()
        if len(f) != 6:
            break
        rows[int(f[0]), int(f[1])] = ([float(v) for v in f[2:5]], f[5])
    return rows


def ply_points(dat: str, kind: str) -> dict[tuple[int, int], list[Vector]]:
    """Section points (s11,s22,s12,s13,s23) by element and ply."""
    points: dict[tuple[int, int], list[Vector]] = {}
    for (element, point), s in layer_rows(dat, " stresses").items():
        points.setdefault((element, (point - 1) // (2 * CORNERS[kind]) + 1), []).append([s[0], s[1], s[3], s[4], s[5]])
    return points


def uniform(exx: float, eyy: float, gxy: float, kx: float, points: list[Vector]) -> list[str]:
    lines = ["*BOUNDARY"]
    for n, (x, y, _) in enumerate(points):
        u = [exx * x + gxy / 2 * y, gxy / 2 * x + eyy * y, -kx * x * x / 2, 0.0, kx * x, 0.0]
        lines += [f"{n + 1},{q + 1},{q + 1},{v:.14g}" for q, v in enumerate(u)]
    return lines


def worked_example(exe: Path, folder: Path, kind: str) -> None:
    e1, e2, _, nu12, _, _, g12, _, _ = PLY
    s1, s2, t = -93.3099, -6.69008, -40.0105
    points, elements = grid(kind, 1, 1, 1.0, 1.0)
    x = (1500.0, 1500.0, 40.0, 246.0, 68.0)
    lines = strengths(deck(kind, points, elements, [(1.0, "PLY", 0.0)]), x, ["*FAIL STRESS,CRITERION=PUCK", "0.25,0.25"])
    lines += ["*STEP", "*STATIC"] + uniform(s1 / e1 - nu12 * s2 / e1, s2 / e2 - nu12 * s1 / e1, t / g12, 0.0, points)
    dat = solve(exe, folder, "example", lines + ["*EL PRINT,ELSET=E", "UR", "*END STEP"])
    ratios, mode = ur_rows(dat)[1, 1]
    check(abs(ratios[0] - 0.5643) < 1e-4 and abs(ratios[1] - 0.06221) < 1e-5 and mode == "PUCK_B",
          f"{kind} UR published example: {ratios[0]:.4f} in mode {mode}, expected 0.5643 in mode B")


def envelope(exe: Path, folder: Path, kind: str) -> None:
    points, elements = grid(kind, 1, 1, 1.0, 1.0)
    layup = [(0.02, "PLY", 0.0)] * 6 + [(0.02, "PLY", 45.0)] * 6 + [(0.02, "PLY", 90.0)] * 6 + [(0.02, "PLY", -30.0)] * 6
    seen, error, count, wrong = set(), 0.0, 0, 0
    for case, strain in enumerate(((4e-3, -2e-3, 3e-3, 2e-2), (-6e-3, 1e-3, 5e-3, -2e-2), (1e-3, -1.2e-2, 1e-2, 0.0),
                                   (9e-3, -2.8e-3, 2e-3, 0.0), (-2e-3, -8e-3, 1.8e-2, 0.0), (-8.5e-3, 2e-3, 1e-3, 0.0))):
        lines = strengths(deck(kind, points, elements, layup), CARBON, ["*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON"])
        lines += ["*STEP", "*STATIC"] + uniform(*strain, points)
        dat = solve(exe, folder, f"envelope_{case}", lines + ["*EL PRINT,ELSET=E", "S,UR", "*END STEP"])
        stress, ratios = ply_points(dat, kind), ur_rows(dat)
        for key, (values, mode) in ratios.items():
            exact = [plane_stress(s, CARBON) for s in stress[key]]
            fibre, matrix = max(e[0] for e in exact), max(e[1] for e in exact)
            if strain[3]:  # bending adds a little interlaminar shear
                matrix = max(all_planes(s, CARBON)[1] for s in stress[key])
            top = max(exact, key=lambda e: max(e[:2]))
            error = max(error, abs(values[1] - fibre) / fibre, abs(values[2] - matrix) / max(matrix, 0.01),
                        abs(values[0] - max(fibre, matrix)) / max(fibre, matrix))
            wrong += mode != top[2]
            seen.add(top[2])
            count += 1
    check(seen == set(MODES) and count == 144 * len(elements) and error < 2e-6 and wrong <= 2,
          f"{kind} UR of {count} plies against the plane-stress formulas, modes {'/'.join(MODES)}: error {error:.1e}, "
          f"other mode name {wrong}")


def interlaminar(exe: Path, folder: Path, kind: str) -> None:
    points, elements = grid(kind, 6, 2, 3.0, 1.0)
    layup = [(0.1, "PLY", 0.0), (0.1, "PLY", 45.0), (0.1, "HEAVY", 90.0), (0.1, "PLY", 90.0), (0.1, "PLY", 0.0)]
    base = strengths(deck(kind, points, elements, layup), CARBON, ["*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON"])
    base += ["*BOUNDARY", "1,1,6", "8,1,6", "15,1,6", "*STEP", "*STATIC", "*CLOAD"]
    output = ["*EL PRINT,ELSET=E", "S,UR", "*EL VTU", "UR,URMAX", "*END STEP"]

    def load(f: float) -> list[str]:
        return [f"7,3,{f / 4:.12g}", f"14,3,{f / 2:.12g}", f"21,3,{f / 4:.12g}"]

    dat = solve(exe, folder, "beam", base + load(20.0) + output)
    stress, ratios = ply_points(dat, kind), ur_rows(dat)
    error, shear = 0.0, 0.0
    for key, (values, _) in ratios.items():
        exact = [all_planes(s, CARBON) for s in stress[key]]
        matrix = max(e[1] for e in exact)
        error = max(error, abs(values[2] - matrix) / max(matrix, 0.01))
        flat = max(plane_stress(s, CARBON)[1] for s in stress[key])
        shear = max(shear, matrix / flat - 1 if flat > 0.2 else 0.0)
    check(len(ratios) == 4 * len(elements) and error < 1e-4 and shear > 0.05,
          f"{kind} UR with interlaminar shear against a search over all planes: error {error:.1e}, "
          f"up to {shear:.0%} above plane stress")

    worst = max(v[0][0] for v in ratios.values())
    dat = solve(exe, folder, "scaled", base + load(20.0 / worst) + output)
    again = max(v[0][0] for v in ur_rows(dat).values())
    check(abs(again - 1) < 1e-5, f"{kind} UR is proportional to the load: {worst:.4f}, load divided by it gives {again:.6f}")

    data, names = read_vtu(folder / "beam_elements.1.vtu")
    good = names["UR_PLY001"] == "UR FIBRE INTERFIBRE MODE" and all(math.isnan(v) for v in data["UR_PLY003"][1])
    for e in range(len(elements)):
        plies = {k[1]: v for k, v in ratios.items() if k[0] == e + 1}
        best = max(plies, key=lambda p: plies[p][0][0])
        good &= abs(data["URMAX"][1][e] / plies[best][0][0] - 1) < 1e-5 and data["URMAX_PLY"][1][e] == best
        good &= data["URMAX_MODE"][1][e] == MODES.index(plies[best][1]) + 11
        for p, (values, _) in plies.items():
            good &= all(abs(a - b) < 1e-5 * (1 + b) for a, b in zip(data[f"UR_PLY{p:03d}"][1][4 * e:], values))
    raw = (folder / "beam_elements.1.vtu").read_bytes()
    legend = raw[raw.index(b'Name="UR_MODES"'):raw.index(b"</Array>")].split(b">")[1].split()
    legend = "".join(chr(int(v)) for v in legend[:-1]).split()
    good &= raw.count(b"<FieldData>") == 1  # VTK reads only the first one
    good &= legend == ([f"{k + 11}={name}" for k, name in enumerate(MODES)]
                       + ["21=VON_MISES"]
                       + [f"{k+31}={name}" for k, name in enumerate(
                           ("MAX_E1_T", "MAX_E1_C", "MAX_E2_T", "MAX_E2_C",
                            "MAX_G12", "MAX_G13", "MAX_G23"))])
    check(good, f"{kind} *EL VTU: UR per ply, URMAX with its ply and mode, mode names, no value without *FAIL STRESS")

    solve(exe, folder, "first", base[:-1] + ["*RESTART,WRITE"] + ["*CLOAD"] + load(10.0) + ["*END STEP"])
    (folder / "second.rin").write_bytes((folder / "first.rout").read_bytes())
    (folder / "second.elstate").write_bytes((folder / "first.elstate").read_bytes())
    dat = solve(exe, folder, "second", ["*RESTART,READ", "*STEP", "*STATIC", "*CLOAD"] + load(20.0) + output)
    again = max(v[0][0] for v in ur_rows(dat).values())
    check(abs(again / worst - 1) < 1e-5, f"{kind} UR after a restart: the strengths are part of the restart file")


def input_errors(exe: Path, folder: Path) -> None:
    points, elements = grid("S3", 1, 1, 1.0, 1.0)
    base = deck("S3", points, elements, [(1.0, "PLY", 0.0)])
    end = ["*STEP", "*STATIC", "*END STEP"]
    for name, x, card, text in (("nofibre", CARBON, ["*FAIL STRESS,CRITERION=PUCK"], "FIBER=GLASS"),
                                ("negative", (1.0, 1.0, -1.0, 1.0, 1.0), ["*FAIL STRESS,CRITERION=PUCK,FIBER=GLASS"], "must not"),
                                ("few", CARBON[:3], ["*FAIL STRESS,CRITERION=PUCK,FIBER=GLASS"], "five strengths"),
                                ("nocriterion", CARBON, ["*FAIL STRESS,FIBER=GLASS"], "CRITERION=PUCK"),
                                ("unknown", CARBON, ["*FAIL STRESS,CRITERION=PUCKER,FIBER=GLASS"], "CRITERION=PUCK")):
        ok, _, log = run(exe, folder, name, strengths(base, x, card) + end)
        check(not ok and text in log, f"*FAIL STRESS input error is reported: {name}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-puck-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            worked_example(exe, folder, kind)
            envelope(exe, folder, kind)
            interlaminar(exe, folder, kind)
        input_errors(exe, folder)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
