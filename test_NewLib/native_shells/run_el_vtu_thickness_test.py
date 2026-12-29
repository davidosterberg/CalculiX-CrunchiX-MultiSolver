#!/usr/bin/env python3
"""Check automatic reference-shell THICKNESS point data in every native VTU."""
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

from run_native_lamina_test import grid
from run_native_laminate_test import read_vtu


MATERIAL = ["*MATERIAL,NAME=M", "*ELASTIC", "210000,0.3", "*DENSITY", "7.85e-9"]


def shell(kind, native=True, tapered=False, composite=False):
    basic = "S3" if kind in ("S3", "S6") else "S4"
    points, elements = grid(basic, 1, 1, 1.0, 1.0)
    if kind in ("S6", "S8", "S8R"):
        middle = {}
        full = []
        for conn in elements:
            extra = []
            for a, b in zip(conn, conn[1:]+conn[:1]):
                key = tuple(sorted((a, b)))
                if key not in middle:
                    points.append([(x+y)/2 for x, y in zip(points[a-1], points[b-1])])
                    middle[key] = len(points)
                extra.append(middle[key])
            full.append(conn + tuple(extra))
        elements = full
    lines = ["*NODE,NSET=N"] + [f"{i},{x},{y},{z}" for i, (x, y, z) in enumerate(points, 1)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{i}," + ",".join(map(str, conn)) for i, conn in enumerate(elements, 1)]
    lines += MATERIAL
    section = "*SHELL SECTION,ELSET=E,OFFSET=0.3" + (",FORM=MITC" if native else "")
    if composite:
        lines += ["*ORIENTATION,NAME=R0", "1,0,0,0,1,0", section + ",COMPOSITE",
                  "0.1,,M,R0", "0.15,,M,R0", "0.2,,M,R0"]
        expected = lambda x, y, z: 0.45
    elif tapered:
        lines += [section + ",MATERIAL=M,NODAL THICKNESS", "1", "*NODAL THICKNESS"]
        lines += [f"{i},{0.2+0.1*x+0.05*y}" for i, (x, y, _) in enumerate(points, 1)]
        expected = lambda x, y, z: 0.2 + 0.1*x + 0.05*y
    else:
        lines += [section + ",MATERIAL=M", "0.25"]
        expected = lambda x, y, z: 0.25
    return lines, points, expected


def static(lines, fields="S,E", steps=1):
    result = lines + ["*BOUNDARY", "N,1,6"]
    for step in range(steps):
        result += ["*STEP", "*STATIC", "*EL VTU", fields, "*END STEP"]
    return result


def run(exe, work, job, lines, expected):
    case = work / job
    case.mkdir()
    (case / f"{job}.inp").write_text("\n".join(lines) + "\n")
    result = subprocess.run([str(exe), job], cwd=case, capture_output=True,
                            text=True, timeout=60,
                            env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = result.stdout + result.stderr
    (case / f"{job}.console.log").write_text(log)
    assert result.returncode == 0 and "*ERROR" not in log and "Job finished" in log, log[-3000:]
    visual = case / "visualizations"
    visual.mkdir()
    for path in list(case.glob("*.vtu")) + list(case.glob("*.pvd")):
        path.rename(visual / path.name)
    pvds = list(visual.glob("*.pvd"))
    assert pvds
    count = 0
    for pvd in pvds:
        frames = ET.parse(pvd).getroot().findall(".//DataSet")
        assert frames
        times = [float(frame.attrib["timestep"]) for frame in frames]
        assert times == sorted(times)
        for frame in frames:
            path = visual / frame.attrib["file"]
            assert path.exists()
            data, _ = read_vtu(path)
            raw = path.read_bytes()
            header = ET.fromstring(raw[:raw.index(b"<AppendedData")] + b"</VTKFile>")
            arrays = header.findall('.//PointData/DataArray[@Name="THICKNESS"]')
            assert len(arrays) == 1 and arrays[0].get("NumberOfComponents") == "1"
            assert not header.findall('.//CellData/DataArray[@Name="THICKNESS"]')
            assert data["THICKNESS"][0] == 1
            thickness = data["THICKNESS"][1]
            assert len(thickness) == len(data["NODE"][1])
            start = 0
            for stop, cell_type, element in zip(data["offsets"][1], data["types"][1], data["ELEMENT"][1]):
                for i in range(start, stop):
                    point = data["points"][1][3*i:3*i+3]
                    target = expected(cell_type, element, point)
                    actual = thickness[i]
                    assert math.isnan(actual) if math.isnan(target) else (
                        math.isfinite(actual) and math.isclose(actual, target, rel_tol=5.e-7, abs_tol=1.e-7)
                    ), (job, path.name, cell_type, element, i, actual, target)
                start = stop
            assert start == len(thickness)
            count += 1
    print("PASS", job, f"({count} VTU frames)")
    return {"job": job, "frames": count, "collections": len(pvds)}


def mixed():
    lines = ["*NODE,NSET=SHELL_NODES", "1,0,0,0", "2,1,0,0", "3,1,1,0", "4,0,1,0",
             "*NODE,NSET=SOLID_NODES", "11,2,0,0", "12,3,0,0", "13,3,1,0", "14,2,1,0",
             "15,2,0,1", "16,3,0,1", "17,3,1,1", "18,2,1,1",
             "*NODE,NSET=BUSH_NODES", "101,4,0,0", "102,5,0,0", "*NODE", "103,0,0.5,0", "104,0,0,0",
             "*ELEMENT,TYPE=S4,ELSET=SHELL", "1,1,2,3,4",
             "*ELEMENT,TYPE=C3D8,ELSET=SOLID", "2,11,12,13,14,15,16,17,18",
             "*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6",
             "*ELEMENT,TYPE=UBUSH,ELSET=BUSH", "3,101,102",
             "*USER SECTION,ELSET=BUSH,CONSTANTS=6", "1000,1000,1000,100,100,100"]
    lines += MATERIAL + ["*SOLID SECTION,ELSET=SOLID,MATERIAL=M",
              "*SHELL SECTION,ELSET=SHELL,MATERIAL=M,FORM=MITC", "0.4",
              "*NSET,NSET=EDGE", "1,4", "*RIGID BODY,NSET=EDGE,REF NODE=103,ROT NODE=104",
              "*STEP", "*STATIC", "*BOUNDARY", "103,1,6", "2,1,6", "3,1,6",
              "SOLID_NODES,1,3", "BUSH_NODES,1,6",
              "*EL VTU", "S,E,UR,URMAX", "*EL VTU,ELSET=SHELL", "S",
              "*EL VTU,ELSET=SOLID", "S", "*EL VTU,ELSET=BUSH", "S", "*END STEP"]
    return lines


def discontinuity():
    return ["*NODE,NSET=N", "1,0,0,0", "2,1,0,0", "3,2,0,0",
            "4,0,1,0", "5,1,1,0", "6,2,1,0", "*ELEMENT,TYPE=S4,ELSET=A", "1,1,2,5,4",
            "*ELEMENT,TYPE=S4,ELSET=B", "2,2,3,6,5"] + MATERIAL + [
            "*SHELL SECTION,ELSET=A,MATERIAL=M,FORM=MITC", "0.2",
            "*SHELL SECTION,ELSET=B,MATERIAL=M,FORM=MITC", "0.7"]


def buckling():
    points, elements = grid("S4", 2, 2, 1.0, 1.0)
    lines = ["*NODE"] + [f"{i},{x},{y},{z}" for i, (x, y, z) in enumerate(points, 1)]
    lines += ["*ELEMENT,TYPE=S4,ELSET=E"]
    lines += [f"{i}," + ",".join(map(str, conn)) for i, conn in enumerate(elements, 1)]
    lines += MATERIAL + ["*SHELL SECTION,ELSET=E,MATERIAL=M,FORM=MITC", "0.25"]
    bounds = ["*BOUNDARY", "1,2,2"]
    for i, (x, y, _) in enumerate(points, 1):
        if x in (0, 1):
            bounds.append(f"{i},1,1,{-0.001*x}")
        if x in (0, 1) or y in (0, 1):
            bounds.append(f"{i},3,3")
    for procedure in ("*STATIC", "*BUCKLE"):
        lines += ["*STEP", procedure] + (["1"] if procedure == "*BUCKLE" else [])
        lines += bounds + ["*EL VTU", "S,E", "*END STEP"]
    return lines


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
        temporary = tempfile.TemporaryDirectory(prefix="ccx-thickness-", dir=approved if approved.is_dir() else None)
        work = Path(temporary.name)
    records = []
    for native, kinds in ((True, ("S3", "S4")), (False, ("S3", "S4", "S4R", "S6", "S8", "S8R"))):
        for kind in kinds:
            for tapered in (False, True):
                lines, _, h = shell(kind, native=native, tapered=tapered)
                job = f"{kind}_{'native' if native else 'expanded'}_{'taper' if tapered else 'constant'}"
                records.append(run(exe, work, job, static(lines), lambda t, e, p, h=h: h(*p)))
    for kind, native in (("S3", True), ("S4", True), ("S8R", False)):
        lines, _, h = shell(kind, native=native, composite=True)
        records.append(run(exe, work, f"{kind}_laminate", static(lines, "UR,URMAX", steps=2),
                           lambda t, e, p, h=h: h(*p)))
    for kind in ("S3", "S4"):
        lines, points, h = shell(kind)
        lines += ["*BOUNDARY"] + [f"{i},1,6" for i, p in enumerate(points, 1) if p[0] == 0]
        lines += ["*STEP", "*FREQUENCY", "1", "*EL VTU", "S,E", "*END STEP"]
        records.append(run(exe, work, f"{kind}_modal", lines, lambda t, e, p, h=h: h(*p)))
    records.append(run(exe, work, "section_jump", static(discontinuity()),
                       lambda t, e, p: 0.2 if e == 1 else 0.7))
    records.append(run(exe, work, "mixed_sets_lines", mixed(),
                       lambda t, e, p: 0.4 if t == 9 else math.nan))
    records.append(run(exe, work, "buckling", buckling(), lambda t, e, p: 0.25))
    # Plane-stress thickness and beam dimensions are not shell thickness.
    for kind in ("CPS4", "CPE4", "B31"):
        points = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
        if kind == "B31":
            points = points[:2]
        lines = ["*NODE,NSET=N"] + [f"{i},{x},{y},{z}" for i, (x, y, z) in enumerate(points, 1)]
        lines += [f"*ELEMENT,TYPE={kind},ELSET=E", "1,1,2" if kind == "B31" else "1,1,2,3,4"] + MATERIAL
        lines += (["*BEAM SECTION,ELSET=E,MATERIAL=M,SECTION=RECT", "0.2,0.3", "0,0,-1"]
                  if kind == "B31" else ["*SOLID SECTION,ELSET=E,MATERIAL=M", "0.8"])
        lines = static(lines)
        if kind != "B31":
            lines = ["N,1,3" if line == "N,1,6" else line for line in lines]
        records.append(run(exe, work, kind.lower(), lines, lambda t, e, p: math.nan))
    (work / "validation.json").write_text(json.dumps({
        "executable": str(exe), "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(), "checks": records}, indent=2))
    print(f"PASS: {len(records)} thickness cases / {sum(r['frames'] for r in records)} VTU frames")
    if temporary:
        temporary.cleanup()


if __name__ == "__main__":
    main()
