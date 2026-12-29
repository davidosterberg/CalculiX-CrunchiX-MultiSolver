#!/usr/bin/env python3
"""Check material-axis Max Strain utilization against recovered ply strains."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

from run_native_lamina_test import deck, grid, material, PLY
from run_native_laminate_test import CORNERS, deck as laminate, layer_rows
from run_native_mises_test import Checks, mises
from run_native_puck_test import CARBON, uniform, ur_rows
from run_rigid_body_test import check_diagnostics


LIMITS = (0.01, 0.008, 0.006, 0.005, 0.02, 0.004, 0.003)
MODES = ("MAX_E1_T", "MAX_E1_C", "MAX_E2_T", "MAX_E2_C", "MAX_G12", "MAX_G13", "MAX_G23")


def reference(e, limits):
    ratios = [abs(e[0])/limits[0 if e[0] >= 0 else 1],
              abs(e[1])/limits[2 if e[1] >= 0 else 3], abs(e[2])/limits[4]]
    if len(limits) == 7:
        ratios += [abs(e[3])/limits[5], abs(e[4])/limits[6]]
    modes = [0 if e[0] >= 0 else 1, 2 if e[1] >= 0 else 3, 4, 5, 6]
    worst = max(range(len(ratios)), key=ratios.__getitem__)
    return (max(ratios), ratios[0], max(ratios[1:])), MODES[modes[worst]]


def in_axes(e, angle):
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    a, b, g, h, k = e
    return (c*c*a+s*s*b+c*s*g, s*s*a+c*c*b-c*s*g,
            -2*c*s*a+2*c*s*b+(c*c-s*s)*g, c*h+s*k, -s*h+c*k)


def base(kind, limits=LIMITS, angle=0, ortho=False):
    points, elements = grid(kind, 1, 1, 1.0, 1.0)
    a = math.radians(angle)
    axes = ([math.cos(a), math.sin(a), 0], [-math.sin(a), math.cos(a), 0])
    lines = deck(kind, points, elements, 0.1, PLY if ortho else (210000, 0.3), axes)
    i = lines.index("*DENSITY")
    lines[i:i] = ["*FAIL STRESS,CRITERION=MAXSTRAIN", ",".join(map(str, limits))]
    return lines, points


def state(points, e):
    a, b, g, h, k = e
    lines = uniform(a, b, g, 0.0, points)
    for i, (x, y, _) in enumerate(points, 1):
        lines += [f"{i},3,3,{h*x+k*y:.14g}"]
    return lines


def output(labels="E,UR", vtu="E,UR,URMAX"):
    lines = ["*EL PRINT,ELSET=E", labels]
    if vtu:
        lines += ["*EL VTU", vtu]
    return lines + ["*END STEP"]


def check(dat, data, kind, limits=LIMITS, exact=None):
    ratios = ur_rows(dat)
    grouped = {}
    if exact is None:
        for (element, point), e in layer_rows(dat, " strains").items():
            ply = (point-1)//(2*CORNERS[kind])+1
            strain = (e[0], e[1], 2*e[3], 2*e[4], 2*e[5])
            grouped.setdefault((element, ply), []).append(reference(strain, limits))
    for key, (values, mode) in ratios.items():
        if exact is None:
            points = grouped[key]
            target = tuple(max(row[0][j] for row in points) for j in range(3))
            expected_mode = max(points, key=lambda row: row[0][0])[1]
        else:
            target, expected_mode = reference(exact, limits)
        assert all(math.isclose(a, b, rel_tol=4.e-6, abs_tol=1.e-8)
                   for a, b in zip(values, target)), (key, values, target)
        assert mode == expected_mode, (key, mode, expected_mode)
        if data:
            e, p = key
            code = 31+MODES.index(mode)
            row = data[f"UR_PLY{p:03d}"][1][4*(e-1):4*e]
            assert all(math.isclose(a, b, rel_tol=4.e-6, abs_tol=1.e-8) for a, b in zip(row[:3], target))
            assert row[3] == code and data["URMAX_MODE"][1][e-1] == code
            assert math.isclose(data["URMAX"][1][e-1], target[0], rel_tol=4.e-6, abs_tol=1.e-8)
    assert ratios
    return max(values[0][0] for values in ratios.values())


def patches(checks, kind):
    cases = [("e1t", (0.005, 0, 0, 0, 0)), ("e1c", (-0.004, 0, 0, 0, 0)),
             ("e2t", (0, 0.003, 0, 0, 0)), ("e2c", (0, -0.0025, 0, 0, 0)),
             ("g12", (0, 0, 0.01, 0, 0)), ("g13", (0, 0, 0, 0.002, 0)),
             ("g23", (0, 0, 0, 0, 0.0015)), ("zero", (0, 0, 0, 0, 0)),
             ("mixed", (0.002, -0.003, 0.005, 0.0005, 0.001))]
    for name, e in cases:
        limits = list(LIMITS)
        if name in ("g13", "g23"):
            limits[5 if name == "g13" else 6] /= 10
        lines, points = base(kind, limits)
        dat, data, _, _ = checks.run(f"{kind}_{name}", lines + ["*STEP", "*STATIC"] + state(points, e) + output())
        # MITC3+ relaxes transverse shear through its condensed bubble,
        # so check recovered strains rather than imposing a nodal-gradient
        # interpretation on section strains in those cases.
        check(dat, data, kind, limits=limits, exact=None if e[3] or e[4] else e)
        if name in ("g13", "g23"):
            assert all(mode == ("MAX_G13" if name == "g13" else "MAX_G23")
                       for _, mode in ur_rows(dat).values())
    for angle in (45, -30, 90):
        lines, points = base(kind, angle=angle, ortho=True)
        e = (0.002, -0.003, 0.005, 0, 0)
        dat, data, _, _ = checks.run(f"{kind}_axes_{angle}", lines + ["*STEP", "*STATIC"] + state(points, e) + output())
        check(dat, data, kind, exact=in_axes(e, angle))
    # Omitting transverse limits is an explicit in-plane-only check.
    lines, points = base(kind, limits=LIMITS[:5])
    e = (0.001, 0, 0, 0.002, 0.0015)
    dat, data, _, _ = checks.run(f"{kind}_inplane", lines + ["*STEP", "*STATIC"] + state(points, e) + output())
    check(dat, data, kind, limits=LIMITS[:5])
    lines, points = base(kind)
    e = (0.002, -0.003, 0.005, 0, 0)
    ratio = reference(e, LIMITS)[0][0]
    scaled = tuple(v/ratio for v in e)
    dat, data, _, _ = checks.run(f"{kind}_scaled", lines + ["*STEP", "*STATIC"] + state(points, scaled) + output())
    assert math.isclose(check(dat, data, kind, exact=scaled), 1.0, rel_tol=4.e-6)
    # Exercise result requests with no explicit stress/strain output.
    dat, data, _, _ = checks.run(f"{kind}_ur_only", lines + ["*STEP", "*STATIC"] + state(points, e) + output("UR", "UR,URMAX"))
    check(dat, data, kind, exact=e)
    dat, data, _, _ = checks.run(f"{kind}_dat_only", lines + ["*STEP", "*STATIC"] + state(points, e) + output("UR", None))
    check(dat, data, kind, exact=e)
    _, data, _, _ = checks.run(f"{kind}_vtu_only", lines + ["*STEP", "*STATIC"] + state(points, e)
                              + ["*EL VTU", "URMAX", "*END STEP"])
    assert all(math.isclose(v, ratio, rel_tol=4.e-6) for v in data["URMAX"][1])
    signed = (LIMITS[0], -LIMITS[1], LIMITS[2], -LIMITS[3], *LIMITS[4:])
    lines, points = base(kind, signed)
    dat, data, _, _ = checks.run(f"{kind}_signed_compression", lines + ["*STEP", "*STATIC"] + state(points, e) + output())
    check(dat, data, kind, exact=e)


def mixed(checks, kind):
    points, elements = grid(kind, 1, 1, 1, 1)
    layers = [(0.1, "PLY", 0), (0.1, "HEAVY", 45), (0.1, "PUCK", 90),
              (0.1, "MISSING", -30), (0.1, "PLY", 45)]
    lines = laminate(kind, points, elements, layers)
    limits = tuple(x/100 for x in LIMITS)
    i = lines.index("*MATERIAL,NAME=HEAVY")
    lines[i:i] = ["*FAIL STRESS,CRITERION=MAXSTRAIN", ",".join(map(str, limits))]
    i = next(i for i, line in enumerate(lines) if line.startswith("*ORIENTATION"))
    lines[i:i] = ["*FAIL STRESS,CRITERION=VONMISES", "355"] + [
        line.replace("NAME=M", "NAME=PUCK") for line in material(PLY)] + [
        "*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON", ",".join(map(str, CARBON[:5])),
        "*MATERIAL,NAME=MISSING", "*ELASTIC", "210000,0.3"]
    lines += ["*STEP", "*STATIC"] + uniform(0.001, -0.0002, 0.002, 0.004, points)
    dat, data, _, _ = checks.run(f"{kind}_mixed_criteria", lines + output("S,E,UR", "S,E,UR,URMAX"))
    rows = ur_rows(dat)
    strains, stresses = layer_rows(dat, " strains"), layer_rows(dat, " stresses")
    for key, (values, mode) in rows.items():
        e, p = key
        if p in (1, 5):
            points_e = [v for (el, ip), v in strains.items() if el == e and (ip-1)//(2*CORNERS[kind])+1 == p]
            exact = [reference((v[0], v[1], 2*v[3], 2*v[4], 2*v[5]), limits) for v in points_e]
            target = tuple(max(v[0][j] for v in exact) for j in range(3))
            assert all(math.isclose(a, b, rel_tol=4.e-6, abs_tol=1.e-8) for a, b in zip(values, target))
            assert mode == max(exact, key=lambda v: v[0][0])[1]
        elif p == 2:
            target = max(mises(v)/355 for (el, ip), v in stresses.items() if el == e and (ip-1)//(2*CORNERS[kind])+1 == p)
            assert all(math.isclose(v, target, rel_tol=4.e-6) for v in values) and mode == "VON_MISES"
        else:
            assert p == 3 and mode.startswith("PUCK")
        actual = data[f"UR_PLY{p:03d}"][1][4*(e-1):4*e]
        assert all(math.isclose(a, b, rel_tol=4.e-6, abs_tol=1.e-8) for a, b in zip(actual[:3], values))
    assert all(math.isnan(v) for v in data["UR_PLY004"][1])
    for e in range(1, len(elements)+1):
        best = max((key for key in rows if key[0] == e), key=lambda key: rows[key][0][0])
        assert best[1] in (1, 5)
        assert data["URMAX_PLY"][1][e-1] == best[1]
        assert data["URMAX_MODE"][1][e-1] == 31+MODES.index(rows[best][1])


def restart_errors(checks):
    lines, points = base("S4")
    e = (0.002, -0.003, 0.005, 0, 0)
    _, _, _, first = checks.run("restart_first", lines + ["*STEP", "*STATIC", "*RESTART,WRITE"] + state(points, e) + output())
    def setup(case):
        for old, new in (("rout", "rin"), ("elstate", "elstate")):
            (case / f"restart_second.{new}").write_bytes((first / f"restart_first.{old}").read_bytes())
    dat, data, _, _ = checks.run("restart_second", ["*RESTART,READ", "*STEP", "*STATIC"] + state(points, e) + output(), setup=setup)
    check(dat, data, "S4", exact=e)
    base_lines, _ = base("S4")
    text = ",".join(map(str, LIMITS))
    tests = [("missing", "", "five or seven"), ("six", ",".join(map(str, LIMITS[:6])), "five or seven"),
             ("eight", text+",1", "five or seven"), ("zero", "0,0.008,0.006,0.005,0.02", "positive strain"),
             ("negative", "-0.01,0.008,0.006,0.005,0.02", "positive strain"),
             ("zero_shear", "0.01,0.008,0.006,0.005,0.02,0,0.003", "positive strain"),
             ("nan", "NaN,0.008,0.006,0.005,0.02", "positive strain"),
             ("inf", "Infinity,0.008,0.006,0.005,0.02", "positive strain"),
             ("second_line", text+"\n0.1,0.2", "one data line")]
    for name, bad, error in tests:
        lines = [bad if line == text else line for line in base_lines]
        checks.run("invalid_"+name, lines + ["*STEP", "*STATIC", "*END STEP"], error=error)
    lines = [line.replace("CRITERION=MAXSTRAIN", "CRITERION=MAXSTRAIN,FIBRE=CARBON") for line in base_lines]
    checks.run("invalid_fibre", lines + ["*STEP", "*STATIC", "*END STEP"], error="do not apply")


def finite_strain(checks, kind, diagnostics):
    # A finite extension followed by a rigid turn must give the same
    # reference-frame Green-Lagrange strain and utilization.
    stretch = 1.02
    green = (stretch*stretch-1)/2
    for angle in (0, 45):
        for turn in (0, 0.4):
            lines, points = base(kind, angle=angle)
            if diagnostics != "unavailable":
                lines += ["*EXPERIMENTAL", "NONLINEAR_DIAGNOSTICS="+diagnostics.upper()]
            lines += ["*STEP,NLGEOM", "*STATIC", "0.1,1,1.e-8,0.1", "*BOUNDARY"]
            for node, (x, y, _) in enumerate(points, 1):
                u = ((math.cos(turn)*stretch-1)*x, 0, -math.sin(turn)*stretch*x,
                     0, turn, 0)
                lines += [f"{node},{d},{d},{v:.16g}" for d, v in enumerate(u, 1)]
            job = f"{kind}_finite_{angle}_{int(turn*10)}"
            dat, data, _, case = checks.run(job, lines + output())
            check_diagnostics(case, job, diagnostics)
            check(dat, data, kind, exact=in_axes((green, 0, 0, 0, 0), angle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--diagnostics", choices=("on", "off", "unavailable"), default="on")
    args = parser.parse_args()
    exe = args.ccx.resolve()
    temporary = None
    if args.work_dir:
        work = args.work_dir.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        approved = Path(os.environ.get("LOCALAPPDATA", "")) / "Temp" / "opencode"
        temporary = tempfile.TemporaryDirectory(prefix="ccx-maxstrain-", dir=approved if approved.is_dir() else None)
        work = Path(temporary.name)
    checks = Checks(exe, work)
    if args.diagnostics == "unavailable":
        print("LIMITATION: nonlinear JSONL diagnostics unavailable in this build")
    for kind in ("S3", "S4"):
        patches(checks, kind)
        mixed(checks, kind)
        finite_strain(checks, kind, args.diagnostics)
    restart_errors(checks)
    (work / "validation.json").write_text(json.dumps({
        "executable": str(exe), "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
        "nonlinear_diagnostics": args.diagnostics, "checks": checks.records}, indent=2))
    print(f"PASS: {len(checks.records)} Max Strain checks")
    if temporary:
        temporary.cleanup()


if __name__ == "__main__":
    main()
