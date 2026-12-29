#!/usr/bin/env python3
"""Check Von Mises shell UR, VTU output, mixed criteria, restart and input errors."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from run_native_lamina_test import deck, grid
from run_native_laminate_test import CORNERS, deck as laminate, layer_rows, read_vtu
from run_native_puck_test import CARBON, uniform, ur_rows


ALLOWABLE = 355.0
E, NU = 210000.0, 0.3


def mises(s):
    # Independent full 3D invariant, including s33. Shell recovery should give s33=0.
    return math.sqrt(((s[0]-s[1])**2 + (s[1]-s[2])**2 + (s[2]-s[0])**2)/2
                     + 3*sum(v*v for v in s[3:6]))


class Checks:
    def __init__(self, exe, work):
        self.exe, self.work, self.records = exe, work, []

    def run(self, job, lines, error=None, setup=None):
        case = self.work / job
        case.mkdir()
        if setup:
            setup(case)
        (case / f"{job}.inp").write_text("\n".join(lines) + "\n")
        result = subprocess.run([str(self.exe), job], cwd=case, capture_output=True,
                                text=True, timeout=60,
                                env=dict(os.environ, OMP_NUM_THREADS="1"))
        log = result.stdout + result.stderr
        (case / f"{job}.console.log").write_text(log)
        if error:
            assert "*ERROR" in log and "Job finished" not in log and error in log, log[-3000:]
            self.records.append({"job": job, "expected_input_error": error})
            return log
        assert result.returncode == 0 and "*ERROR" not in log and "Job finished" in log, log[-3000:]
        visual = case / "visualizations"
        visual.mkdir()
        for path in list(case.glob("*.pvd")) + list(case.glob("*.vtu")):
            path.rename(visual / path.name)
        pvd = visual / f"{job}_elements.pvd"
        data, names = {}, {}
        if pvd.exists():
            frames = ET.parse(pvd).getroot().findall(".//DataSet")
            assert frames
            times = [float(frame.attrib["timestep"]) for frame in frames]
            assert times == sorted(times)
            for frame in frames:
                assert (visual / frame.attrib["file"]).exists()
            data, names = read_vtu(visual / frames[-1].attrib["file"])
        self.records.append({"job": job, "passed": True})
        dat = case / f"{job}.dat"
        return dat.read_text() if dat.exists() else "", data, names, case


def isotropic(kind, criterion="VONMISES", strength=str(ALLOWABLE), angle=0):
    points, elements = grid(kind, 1, 1, 1.0, 1.0)
    a = math.radians(angle)
    axes = ([math.cos(a), math.sin(a), 0], [-math.sin(a), math.cos(a), 0])
    lines = deck(kind, points, elements, 0.1, (E, NU), axes)
    at = lines.index("*DENSITY")
    if criterion:
        lines[at:at] = [f"*FAIL STRESS,CRITERION={criterion}", strength]
    return points, elements, lines


def output(print_stress=True):
    return (["*EL PRINT,ELSET=E", "S,UR"] if print_stress else []) + [
        "*EL VTU", "UR,URMAX", "*END STEP"]


def check_rows(dat, data, kind, expected=None, allowables=None):
    rows = ur_rows(dat)
    stresses = layer_rows(dat, " stresses")
    nside = 2*CORNERS[kind]
    maxima = {}
    for (element, point), s in stresses.items():
        ply = (point-1)//nside + 1
        allowable = ALLOWABLE if allowables is None else allowables[ply]
        maxima[element, ply] = max(maxima.get((element, ply), 0), mises(s)/allowable)
    for key, (ratios, mode) in rows.items():
        assert mode == "VON_MISES", (key, mode)
        target = maxima[key] if expected is None else expected
        assert all(math.isclose(v, target, rel_tol=3.e-6, abs_tol=1.e-8) for v in ratios), (key, ratios, target)
        e, p = key
        values = data[f"UR_PLY{p:03d}"][1][4*(e-1):4*e]
        assert all(math.isclose(v, target, rel_tol=3.e-6, abs_tol=1.e-8) for v in values[:3])
        assert values[3] == 21
        assert math.isclose(data["URMAX"][1][e-1], target, rel_tol=3.e-6, abs_tol=1.e-8)
        assert data["URMAX_PLY"][1][e-1] == p and data["URMAX_MODE"][1][e-1] == 21
    assert rows
    return max(values[0][0] for values in rows.values())


def patches(checks, kind):
    cases = [("tension", 355, 0, 0), ("compression", -177.5, 0, 0),
             ("biaxial", 355, 355, 0), ("shear", 0, 0, 355/math.sqrt(3)),
             ("mixed", 123, -74, 33), ("mixed_reverse", -123, 74, -33),
             ("zero", 0, 0, 0)]
    for name, sx, sy, tau in cases:
        points, _, base = isotropic(kind)
        strain = ((sx-NU*sy)/E, (sy-NU*sx)/E, 2*(1+NU)*tau/E)
        lines = base + ["*STEP", "*STATIC"] + uniform(*strain, 0.0, points) + output()
        dat, data, _, _ = checks.run(f"{kind}_{name}", lines)
        check_rows(dat, data, kind, mises((sx, sy, 0, tau, 0, 0))/ALLOWABLE)
    # Rotating material axes cannot change an isotropic invariant.
    points, _, base = isotropic(kind, criterion="MISES", angle=45)
    state = uniform(0.001, -0.0003, 0.002, 0.0, points)
    dat, data, _, _ = checks.run(f"{kind}_axes_alias", base + ["*STEP", "*STATIC"] + state + output())
    ratio = check_rows(dat, data, kind)
    scaled = uniform(0.001/ratio, -0.0003/ratio, 0.002/ratio, 0.0, points)
    dat, data, _, _ = checks.run(f"{kind}_unit_ratio", base + ["*STEP", "*STATIC"] + scaled + output())
    check_rows(dat, data, kind, 1.0)
    # UR alone must request stress recovery without a separate S output card.
    _, data, _, _ = checks.run(f"{kind}_vtu_only", base + ["*STEP", "*STATIC"] + state + output(False))
    assert all(math.isclose(v, ratio, rel_tol=3.e-6) for v in data["URMAX"][1])
    _, data, _, _ = checks.run(f"{kind}_urmax_only", base + ["*STEP", "*STATIC"] + state
                               + ["*EL VTU", "URMAX", "*END STEP"])
    assert "UR_PLY001" not in data
    assert all(math.isclose(v, ratio, rel_tol=3.e-6) for v in data["URMAX"][1])
    # No strengths: no invented zero utilization.
    points, _, base = isotropic(kind, criterion=None)
    _, data, _, _ = checks.run(f"{kind}_missing", base + ["*STEP", "*STATIC"] + state + output(False))
    assert all(math.isnan(v) for v in data["UR_PLY001"][1])
    assert all(math.isnan(v) for v in data["URMAX"][1])
    assert all(v == 0 for v in data["URMAX_PLY"][1] + data["URMAX_MODE"][1])


def mixed_and_shear(checks, kind):
    points, elements = grid(kind, 2, 1, 2.0, 1.0)
    layers = [(0.1, "PLY", 0.0), (0.1, "HEAVY", 45.0),
              (0.1, "MISSING", 90.0), (0.1, "HEAVY", -30.0)]
    base = laminate(kind, points, elements, layers)
    i = base.index("*MATERIAL,NAME=HEAVY")
    base[i:i] = ["*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON", ",".join(map(str, CARBON[:5]))]
    i = next(i for i, line in enumerate(base) if line.startswith("*ORIENTATION"))
    base[i:i] = ["*FAIL STRESS,CRITERION=VONMISES", "100", "*MATERIAL,NAME=MISSING",
                 "*ELASTIC", "210000,0.3"]
    loads = ["*BOUNDARY", "1,1,6", "4,1,6", "*STEP", "*STATIC", "*CLOAD", "3,3,1", "6,3,1"]
    dat, data, _, _ = checks.run(f"{kind}_mixed_criteria_shear", base + loads + output())
    rows, stresses = ur_rows(dat), layer_rows(dat, " stresses")
    transverse = 0
    for (element, ply), (values, mode) in rows.items():
        points_s = [s for (e, p), s in stresses.items()
                    if e == element and (p-1)//(2*CORNERS[kind])+1 == ply]
        if ply in (2, 4):
            target = max(mises(s)/100 for s in points_s)
            assert mode == "VON_MISES" and all(math.isclose(v, target, rel_tol=3.e-6) for v in values)
            transverse = max(transverse, max(abs(s[4])+abs(s[5]) for s in points_s))
        else:
            assert ply == 1 and mode.startswith("PUCK")
    assert transverse > 1.e-3
    assert all(math.isnan(v) for v in data["UR_PLY003"][1])
    for e in range(1, len(elements)+1):
        best = max((key for key in rows if key[0] == e), key=lambda key: rows[key][0][0])
        assert math.isclose(data["URMAX"][1][e-1], rows[best][0][0], rel_tol=3.e-6)
        assert data["URMAX_PLY"][1][e-1] == best[1]
        code = 21 if rows[best][1] == "VON_MISES" else (
            "PUCK_FT", "PUCK_FC", "PUCK_A", "PUCK_B", "PUCK_C").index(rows[best][1])+11
        assert data["URMAX_MODE"][1][e-1] == code


def restart_and_errors(checks):
    points, _, base = isotropic("S4")
    state = uniform(0.001, 0.0, 0.0, 0.0, points)
    _, _, _, first = checks.run("restart_first", base + ["*STEP", "*STATIC", "*RESTART,WRITE"] + state + output())
    def setup(case):
        for old, new in (("rout", "rin"), ("elstate", "elstate")):
            (case / f"restart_second.{new}").write_bytes((first / f"restart_first.{old}").read_bytes())
    dat, data, _, _ = checks.run("restart_second", ["*RESTART,READ", "*STEP", "*STATIC"] + state + output(), setup=setup)
    check_rows(dat, data, "S4")
    for name, strength, criterion, error in (
            ("missing", "", "VONMISES", "exactly one"),
            ("zero", "0", "VONMISES", "positive allowable"),
            ("negative", "-355", "VONMISES", "positive allowable"),
            ("nan", "NaN", "VONMISES", "positive allowable"),
            ("infinite", "Infinity", "VONMISES", "positive allowable"),
            ("extra", "355,400", "VONMISES", "exactly one"),
            ("second_line", "355\n0.3,0.3", "VONMISES", "one data line"),
            ("fiber", "355", "VONMISES,FIBER=CARBON", "do not apply"),
            ("unknown", "355", "VONMISE", "unknown")):
        _, _, base = isotropic("S4", criterion, strength)
        checks.run("invalid_"+name, base + ["*STEP", "*STATIC", "*END STEP"], error=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    exe = args.ccx.resolve()
    temporary = None
    if args.work_dir:
        work = args.work_dir.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        approved = Path(os.environ.get("LOCALAPPDATA", "")) / "Temp" / "opencode"
        temporary = tempfile.TemporaryDirectory(prefix="ccx-mises-", dir=approved if approved.is_dir() else None)
        work = Path(temporary.name)
    checks = Checks(exe, work)
    for kind in ("S3", "S4"):
        patches(checks, kind)
        mixed_and_shear(checks, kind)
    restart_and_errors(checks)
    (work / "validation.json").write_text(json.dumps({
        "executable": str(exe), "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
        "checks": checks.records}, indent=2))
    print(f"PASS: {len(checks.records)} Von Mises UR checks")
    if temporary:
        temporary.cleanup()


if __name__ == "__main__":
    main()
