#!/usr/bin/env python3
"""Check independent criteria on one ply, their envelope, output and restart."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from run_native_lamina_test import PLY, deck, grid, material
from run_native_laminate_test import deck as laminate
from run_native_maxstrain_test import LIMITS
from run_native_mises_test import Checks
from run_native_puck_test import CARBON, uniform, ur_rows
from run_rigid_body_test import check_diagnostics
from run_el_vtu_thickness_test import mixed as mixed_geometry


NAMES = {1: "PUCK", 2: "VONMISES", 3: "MAXSTRAIN"}


def cards(order, winner=None):
    lines = []
    for criterion in order:
        factor = 0.01 if criterion == winner else 1
        if criterion == 1:
            lines += ["*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON",
                      ",".join(str(factor*x) for x in CARBON[:5])]
        elif criterion == 2:
            lines += ["*FAIL STRESS,CRITERION=VONMISES", str(500*factor)]
        else:
            lines += ["*FAIL STRESS,CRITERION=MAXSTRAIN",
                      ",".join(str(factor*x) for x in LIMITS)]
    return lines


def base(kind, order, winner=None):
    points, elements = grid(kind, 1, 1, 1, 1)
    lines = deck(kind, points, elements, 0.1, PLY, ([1, 0, 0], [0, 1, 0]))
    i = lines.index("*DENSITY")
    lines[i:i] = cards(order, winner)
    return lines, points


def output(labels="UR,URALL", vtu="UR,URMAX"):
    lines = ["*EL PRINT,ELSET=E", labels]
    if vtu:
        lines += ["*EL VTU", vtu]
    return lines + ["*END STEP"]


def all_rows(dat):
    rows = {}
    for line in dat[dat.rindex(" criterion checks"):].splitlines()[2:]:
        fields = line.split()
        if not fields:
            if rows:
                break
            continue
        if len(fields) != 8:
            break
        e, p, c = map(int, fields[:3])
        assert fields[7] == NAMES[c]
        rows[e, p, c] = (tuple(map(float, fields[3:6])), fields[6])
    return rows


def close(a, b):
    assert len(a) == len(b)
    assert all(math.isclose(x, y, rel_tol=5.e-6, abs_tol=1.e-8)
               for x, y in zip(a, b)), (a, b)


def check(dat, data, expected, references=None):
    # expected maps (element, ply) to the criteria actually on its material.
    rows, envelope = all_rows(dat), ur_rows(dat)
    assert set(rows) == {(e, p, c) for (e, p), criteria in expected.items() for c in criteria}
    for (e, p), criteria in expected.items():
        for c in criteria:
            values, mode = rows[e, p, c]
            if references is not None:
                reference, reference_mode = references[c][e, p]
                close(values, reference)
                assert mode == reference_mode
            if data:
                actual = data[f"UR_PLY{p:03d}_{NAMES[c]}"][1][4*(e-1):4*e]
                close(actual[:3], values)
                assert int(actual[3])//10 == c
        winner = min(criteria, key=lambda c: (-rows[e, p, c][0][0], c))
        values, mode = rows[e, p, winner]
        close(envelope[e, p][0], values)
        assert envelope[e, p][1] == mode
        if data:
            actual = data[f"UR_PLY{p:03d}"][1][4*(e-1):4*e]
            close(actual[:3], values)
            assert int(actual[3])//10 == winner
    if data:
        for e in sorted({key[0] for key in expected}):
            keys = [key for key in rows if key[0] == e]
            # Exact ties: lowest ply, then lowest stable criterion id.
            best = min(keys, key=lambda key: (-rows[key][0][0], key[1], key[2]))
            close((data["URMAX"][1][e-1],), (rows[best][0][0],))
            assert data["URMAX_PLY"][1][e-1] == best[1]
            assert data["URMAX_CRITERION"][1][e-1] == best[2]
            per_ply = data[f"UR_PLY{best[1]:03d}_{NAMES[best[2]]}"][1]
            assert data["URMAX_MODE"][1][e-1] == per_ply[4*(e-1)+3]
    return rows


def step(points, nonlinear=False, diagnostics="unavailable"):
    if not nonlinear:
        return ["*STEP", "*STATIC"] + uniform(0.002, -0.001, 0.004, 0.003, points)
    lines = []
    if diagnostics != "unavailable":
        lines += ["*EXPERIMENTAL", "NONLINEAR_DIAGNOSTICS="+diagnostics.upper()]
    lines += ["*STEP,NLGEOM", "*STATIC", "0.1,1,1.e-8,0.1", "*BOUNDARY"]
    turn, stretch = 0.4, 1.02
    for n, (x, y, _) in enumerate(points, 1):
        values = ((math.cos(turn)*stretch-1)*x, 0, -math.sin(turn)*stretch*x, 0, turn, 0)
        lines += [f"{n},{d},{d},{v:.16g}" for d, v in enumerate(values, 1)]
    return lines


def comparisons(checks, kind, diagnostics, nonlinear=False):
    prefix = f"{kind}_{'nl' if nonlinear else 'linear'}"
    references = {}
    for c in NAMES:
        lines, points = base(kind, (c,))
        job = f"{prefix}_single_{c}"
        dat, _, _, case = checks.run(job, lines + step(points, nonlinear, diagnostics) + output())
        if nonlinear:
            check_diagnostics(case, job, diagnostics)
        references[c] = ur_rows(dat)
    previous = None
    orders = itertools.permutations(NAMES) if not nonlinear else ((1, 2, 3), (3, 2, 1))
    for order in orders:
        lines, points = base(kind, order)
        job = f"{prefix}_order_"+"".join(map(str, order))
        dat, data, _, case = checks.run(job, lines + step(points, nonlinear, diagnostics) + output())
        if nonlinear:
            check_diagnostics(case, job, diagnostics)
        expected = {key: tuple(NAMES) for key in references[1]}
        rows = check(dat, data, expected, references)
        if previous is not None:
            assert rows == previous
        previous = rows
        # Criterion identity is integer cell data with one shared legend.
        pvd = ET.parse(case / "visualizations" / f"{job}_elements.pvd")
        last = pvd.getroot().findall(".//DataSet")[-1].attrib["file"]
        raw = (case / "visualizations" / last).read_bytes()
        xml = ET.fromstring(raw[:raw.index(b"<AppendedData")] + b"</VTKFile>")
        field = xml.find('.//CellData/DataArray[@Name="URMAX_CRITERION"]')
        assert field is not None and field.attrib["type"] == "Int32"
        legend = xml.find('.//FieldData/Array[@Name="UR_CRITERIA"]')
        text = "".join(chr(int(v)) for v in legend.text.split() if int(v))
        assert text.split() == [f"{c}={NAMES[c]}" for c in NAMES]


def winners_and_requests(checks, kind):
    for winner in NAMES:
        lines, points = base(kind, (1, 2, 3), winner)
        dat, data, _, _ = checks.run(f"{kind}_winner_{winner}", lines + step(points) + output())
        expected = {key: tuple(NAMES) for key in ur_rows(dat)}
        check(dat, data, expected)
        assert all(c == winner for c in data["URMAX_CRITERION"][1])
    lines, points = base(kind, (3, 1, 2))
    for label, fields in (("only_max", ["*EL VTU", "URMAX"]),
                          ("only_all", ["*EL PRINT,ELSET=E", "URALL"])):
        dat, data, _, _ = checks.run(f"{kind}_{label}", lines + step(points) + fields + ["*END STEP"])
        if label == "only_max":
            assert "UR_PLY001" not in data and "URMAX_CRITERION" in data
            assert all(c in NAMES for c in data["URMAX_CRITERION"][1])
        else:
            assert len(all_rows(dat)) == (6 if kind == "S3" else 3)
    # All zero ratios tie: independent of declaration order, choose id 1.
    dat, data, _, _ = checks.run(f"{kind}_zero_tie", lines + ["*STEP", "*STATIC"]
                               + uniform(0, 0, 0, 0, points) + output())
    assert all(v == 0 for v in data["URMAX"][1])
    assert all(c == 1 for c in data["URMAX_CRITERION"][1])


def laminate_and_geometry(checks):
    # Two elements with different materials must scope their criteria in both
    # text output and VTU arrays, not borrow the first element's material.
    points, elements = grid("S4", 2, 1, 2, 1)
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.14g}" for v in p)
                                for i, p in enumerate(points)]
    lines += ["*ELEMENT,TYPE=S4,ELSET=E"]
    lines += [f"{i + 1}," + ",".join(map(str, e)) for i, e in enumerate(elements)]
    lines += ["*ELSET,ELSET=E1", "1,", "*ELSET,ELSET=E2", "2,"]
    m1 = [line.replace("NAME=M", "NAME=M1") for line in material((210000, 0.3))]
    m2 = [line.replace("NAME=M", "NAME=M2") for line in material((210000, 0.3))]
    i = m1.index("*DENSITY")
    m1[i:i] = ["*FAIL STRESS,CRITERION=MAXSTRAIN", ",".join(map(str, LIMITS))]
    i = m2.index("*DENSITY")
    m2[i:i] = ["*FAIL STRESS,CRITERION=VONMISES", "500"]
    lines += m1 + m2
    lines += ["*SHELL SECTION,ELSET=E1,MATERIAL=M1,FORM=MITC4+", "0.1"]
    lines += ["*SHELL SECTION,ELSET=E2,MATERIAL=M2,FORM=MITC4+", "0.1"]
    dat, data, _, _ = checks.run("element_scoping", lines + step(points) + output())
    check(dat, data, {(1, 1): (3,), (2, 1): (2,)})
    assert "UR_PLY001_PUCK" not in data
    assert data["UR_PLY001_MAXSTRAIN"][1][3] // 10 == 3
    assert data["UR_PLY001_VONMISES"][1][7] // 10 == 2
    assert data["URMAX_CRITERION"][1] == (3, 2)
    assert all(math.isnan(v) for v in data["UR_PLY001_VONMISES"][1][:4])
    assert all(math.isnan(v) for v in data["UR_PLY001_MAXSTRAIN"][1][4:8])
    # URALL with no *FAIL STRESS must print its header without rows.
    bare = deck("S4", points, elements, 0.1, PLY, ([1, 0, 0], [0, 1, 0]))
    dat, _, _, _ = checks.run("urall_no_criteria", bare + step(points)
                               + ["*EL PRINT,ELSET=E", "URALL", "*END STEP"])
    assert " criterion checks " in dat and not all_rows(dat)
    # A laminate also scopes criteria per layer material.
    points, elements = grid("S4", 1, 1, 1, 1)
    layers = [(0.1, "PLY", 0), (0.1, "HEAVY", 45), (0.1, "MISSING", 90), (0.1, "PLY", -30)]
    lines = laminate("S4", points, elements, layers)
    i = lines.index("*MATERIAL,NAME=HEAVY")
    lines[i:i] = cards((3, 1, 2))
    i = next(i for i, line in enumerate(lines) if line.startswith("*ORIENTATION"))
    lines[i:i] = cards((1,)) + [line.replace("NAME=M", "NAME=MISSING") for line in material(PLY)]
    dat, data, _, _ = checks.run("laminate_scoping", lines + step(points) + output())
    check(dat, data, {(1, 1): (1, 2, 3), (1, 2): (1,), (1, 4): (1, 2, 3)})
    assert all(math.isnan(v) for v in data["UR_PLY003"][1])
    for name in NAMES.values():
        assert all(math.isnan(v) for v in data[f"UR_PLY003_{name}"][1])
    for name in ("VONMISES", "MAXSTRAIN"):
        assert all(math.isnan(v) for v in data[f"UR_PLY002_{name}"][1])
    # Solid/connector/spider rows must remain unavailable, even when the
    # same material also has valid criteria on a shell.
    lines = mixed_geometry()
    i = next(i for i, line in enumerate(lines) if line.startswith("*SOLID SECTION"))
    lines[i:i] = cards((1, 2, 3))
    _, data, _, _ = checks.run("mixed_geometry", lines)
    for i, cell in enumerate(data["types"][1]):
        if cell == 9:
            assert data["URMAX_CRITERION"][1][i] == 1
        else:
            assert math.isnan(data["URMAX"][1][i]) and data["URMAX_CRITERION"][1][i] == 0
            for name in NAMES.values():
                assert all(math.isnan(v) for v in data[f"UR_PLY001_{name}"][1][4*i:4*i+4])


def restart_and_errors(checks):
    lines, points = base("S4", (3, 1, 2))
    dat, data, _, case = checks.run("restart_first", lines + ["*STEP", "*STATIC", "*RESTART,WRITE"]
                                   + uniform(0.002, -0.001, 0.004, 0.003, points) + output())
    original = all_rows(dat)
    def setup(folder):
        for old, new in (("rout", "rin"), ("elstate", "elstate")):
            (folder / f"restart_second.{new}").write_bytes((case / f"restart_first.{old}").read_bytes())
    dat, data, _, _ = checks.run("restart_second", ["*RESTART,READ"] + step(points) + output(), setup=setup)
    assert all_rows(dat) == original
    check(dat, data, {(1, 1): (1, 2, 3)})
    for c in NAMES:
        lines, points = base("S4", (c, c))
        checks.run(f"duplicate_{c}", lines + step(points) + output(), error="duplicate criterion")
    lines, points = base("S4", (2,))
    i = lines.index("*DENSITY")
    lines[i:i] = ["*FAIL STRESS,CRITERION=MISES", "355"]
    checks.run("duplicate_alias", lines + step(points) + output(), error="duplicate criterion")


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
        temporary = tempfile.TemporaryDirectory(prefix="ccx-multicrit-", dir=approved if approved.is_dir() else None)
        work = Path(temporary.name)
    if args.diagnostics == "unavailable":
        print("LIMITATION: nonlinear JSONL diagnostics unavailable in this build")
    checks = Checks(exe, work)
    for kind in ("S3", "S4"):
        comparisons(checks, kind, args.diagnostics)
        winners_and_requests(checks, kind)
    comparisons(checks, "S4", args.diagnostics, nonlinear=True)
    laminate_and_geometry(checks)
    restart_and_errors(checks)
    (work / "validation.json").write_text(json.dumps({
        "executable": str(exe), "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
        "nonlinear_diagnostics": args.diagnostics, "checks": checks.records}, indent=2))
    print(f"PASS: {len(checks.records)} multi-criterion checks")
    if temporary:
        temporary.cleanup()


if __name__ == "__main__":
    main()
