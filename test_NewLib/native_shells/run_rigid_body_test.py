#!/usr/bin/env python3
"""Check solid/shell rigid bodies against exact rigid-motion patches."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile
import xml.etree.ElementTree as ET


TRANSLATION = (0.05, -0.02, 0.1)
ROTATION = (0.1, -0.15, 0.2)
REFERENCE = (0.0, 0.5, 0.0)


def mesh(kind):
    if kind == "C3D8":
        nodes = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                 (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
                 (2, 0, 0), (2, 1, 0), (2, 0, 1), (2, 1, 1)]
        elements = [(1, 2, 3, 4, 5, 6, 7, 8), (2, 9, 10, 3, 6, 11, 12, 7)]
        rigid = [1]
    elif kind == "S4":
        nodes = [(x, y, 0) for y in (0, 1) for x in range(5)]
        elements = [(i, i+1, i+6, i+5) for i in range(1, 5)]
        rigid = [1, 2, 3]
    else:
        nodes = [(x, y, 0) for y in (0, 1) for x in range(3)]
        elements = [(1, 2, 5), (1, 5, 4), (2, 3, 6), (2, 6, 5)]
        rigid = [1, 2]
    return nodes, elements, rigid


def deck(kind, nonlinear, selection, interface, diagnostics, expanded=False):
    nodes, elements, rigid = mesh(kind)
    members = sorted({n for e in rigid for n in elements[e-1]})
    lines = ["*HEADING", "Rigid-body motion patch", "*NODE,NSET=MEMBER_OUTPUT"]
    lines += [f"{n},{x},{y},{z}" for n, (x, y, z) in enumerate(nodes, 1)]
    lines += ["*NODE", "100,0,0.5,0", "101,0,0,0",
              f"*ELEMENT,TYPE={kind},ELSET=ALL_ELEMENTS"]
    lines += [f"{e}," + ",".join(map(str, conn))
              for e, conn in enumerate(elements, 1)]
    lines += ["*NSET,NSET=MEMBERS", ",".join(map(str, members))]
    if selection == "generated":
        lines += ["*ELSET,ELSET=RIGID_ELEMENTS,GENERATE", f"1,{rigid[-1]},1"]
    else:
        lines += ["*ELSET,ELSET=RIGID_ELEMENTS", ",".join(map(str, rigid))]
    select = "NSET=MEMBERS" if selection == "nodes" else "ELSET=RIGID_ELEMENTS"
    lines += [f"*RIGID BODY,{select},REF NODE=100,ROT NODE=101",
              "*MATERIAL,NAME=MAT", "*ELASTIC", "210000,0.3"]
    if kind == "C3D8":
        lines += ["*SOLID SECTION,ELSET=ALL_ELEMENTS,MATERIAL=MAT"]
    else:
        form = "" if expanded else ",FORM=MITC"
        lines += [f"*SHELL SECTION,ELSET=ALL_ELEMENTS,MATERIAL=MAT{form}", "0.1"]
    if nonlinear and diagnostics != "unavailable":
        lines += ["*EXPERIMENTAL", f"NONLINEAR_DIAGNOSTICS={diagnostics.upper()}"]
    lines += ["*STEP" + (",NLGEOM" if nonlinear else ""), "*STATIC",
              "0.1,1,1.e-8,0.1", "*BOUNDARY"]
    lines += [f"100,{i},{i},{v}" for i, v in enumerate(TRANSLATION, 1)]
    node, first = (100, 4) if interface == "ref" else (101, 1)
    lines += [f"{node},{i},{i},{v}" for i, v in enumerate(ROTATION, first)]
    lines += ["*NODE PRINT,NSET=MEMBER_OUTPUT", "U", "*EL FILE", "S,E",
              "*EL VTU", "S,E", "*END STEP"]
    return "\n".join(lines) + "\n"


def motion(point, nonlinear):
    r = [a-b for a, b in zip(point, REFERENCE)]
    w = ROTATION
    cross = [w[1]*r[2]-w[2]*r[1], w[2]*r[0]-w[0]*r[2], w[0]*r[1]-w[1]*r[0]]
    if not nonlinear:
        return [t+c for t, c in zip(TRANSLATION, cross)]
    angle = math.sqrt(sum(x*x for x in w))
    c, s = math.cos(angle), math.sin(angle)/angle
    dot = sum(a*b for a, b in zip(w, r))
    return [t+(c-1)*x+s*cr+(1-c)*wi*dot/angle**2
            for t, x, cr, wi in zip(TRANSLATION, r, cross, w)]


def read_vtu(path):
    """Read the native writer's raw appended arrays without a VTK dependency."""
    data = path.read_bytes()
    end = data.index(b"<AppendedData")
    start = data.index(b"_", end) + 1
    xml = ET.fromstring(data[:end] + b"</VTKFile>")
    arrays = {}
    for array in xml.findall(".//PointData/DataArray"):
        offset = start + int(array.attrib["offset"])
        size = struct.unpack_from("<Q", data, offset)[0]
        code = {"Float32": "f", "Int32": "i", "Float64": "d"}[array.attrib["type"]]
        width = struct.calcsize(code)
        values = struct.unpack_from(f"<{size//width}{code}", data, offset+8)
        ncomp = int(array.get("NumberOfComponents", "1"))
        arrays[array.attrib["Name"]] = [values[i:i+ncomp]
                                        for i in range(0, len(values), ncomp)]
    return arrays


def check_diagnostics(case, job, mode):
    path = case / f"{job}.nldiag.jsonl"
    if mode == "off":
        assert not path.exists(), "Recording disabled but JSONL was created"
    elif mode == "on":
        records = [json.loads(line) for line in path.read_text().splitlines()]
        iterations = [r for r in records if r["event"] == "iteration"]
        assert iterations, "No nonlinear iteration records"
        contexts = {tuple(map(int, line.split()[:4]))
                    for line in (case / f"{job}.cvg").read_text().splitlines()
                    if re.match(r"\s*\d+\s+\d+\s+\d+\s+\d+", line)}
        for r in iterations:
            assert tuple(r[k] for k in ("step", "increment", "attempt",
                                       "newton_iteration")) in contexts


def solve(exe, work, kind, nonlinear, selection, interface, diagnostics,
          expanded=False, loaded=False, transition=False, iterative=False):
    job = "_".join((kind.lower(), "nl" if nonlinear else "lin", selection,
                    interface, "expanded" if expanded else "native"))
    if loaded:
        job += "_loaded"
    if transition:
        job += "_transition"
    if iterative:
        job += "_plastic_material"
    case = work / job
    case.mkdir()
    text = deck(kind, nonlinear, selection, interface, diagnostics, expanded)
    if iterative:
        # A high yield stress keeps this motion patch elastic, but the
        # constitutive law requires the iterative solver with NLGEOM off.
        text = text.replace("210000,0.3", "210000,0.3\n*PLASTIC\n1.e9,0")
        if diagnostics != "unavailable":
            text = text.replace("*STEP", "*EXPERIMENTAL\nNONLINEAR_DIAGNOSTICS="
                                + diagnostics.upper() + "\n*STEP", 1)
    if loaded:
        load = 100 if kind == "C3D8" else 0.01
        text = text.replace("*NODE PRINT", f"*CLOAD\n{len(mesh(kind)[0])},3,{load}\n*NODE PRINT")
    if transition:
        header, step = text.split("*STEP", 1)
        text = header + "*STEP" + step.replace(",NLGEOM", "", 1) + "*STEP" + step
    (case / f"{job}.inp").write_text(text)
    result = subprocess.run([str(exe), job], cwd=case, capture_output=True,
                            text=True, timeout=60,
                            env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = result.stdout + result.stderr
    (case / f"{job}.console.log").write_text(log)
    if expanded:
        # complete shell elements in the body: they follow the rigid motion
        # (an edge alone is refused, cf. run_silent_decks_test.py)
        assert result.returncode == 0 and "Job finished" in log, log[-3000:]
        nodes, elements, rigid = mesh(kind)
        final = (case / f"{job}.dat").read_text().split("displacements")[-1]
        rows = {int(r[0]): list(map(float, r[1:4]))
                for r in map(str.split, final.splitlines())
                if len(r) >= 4 and r[0].isdigit()}
        error = max(abs(a-b) for n in {n for e in rigid for n in elements[e-1]}
                    for a, b in zip(rows[n], motion(nodes[n-1], nonlinear)))
        assert error < 2.e-5, (job, error)
        return {"job": job, "max_motion_error": error}
    assert result.returncode == 0 and "Job finished" in log, log[-3000:]
    assert "*ERROR" not in log, log[-3000:]
    assert re.search(r"degrees of freedom per node:\s+6", log), "Missing ref-node storage"
    assert ("effects are turned on" in log) == nonlinear, "Procedure changed"
    if nonlinear or iterative:
        check_diagnostics(case, job, diagnostics)
    if iterative:
        assert re.search(r"\s*1\s+\d+\s+\d+\s+\d+",
                         (case / f"{job}.cvg").read_text()), "No iterations exercised"
    visual = case / "visualizations"
    visual.mkdir()
    for path in list(case.glob("*.vtu")) + list(case.glob("*.pvd")):
        path.rename(visual / path.name)
    frames = ET.parse(visual / f"{job}_elements.pvd").getroot().findall(".//DataSet")
    assert frames
    times = [float(frame.attrib["timestep"]) for frame in frames]
    assert times == sorted(times) and abs(times[-1]-(2 if transition else 1)) < 1.e-8
    for frame in frames:
        assert (visual / frame.attrib["file"]).exists()
    arrays = read_vtu(visual / frames[-1].attrib["file"])
    nodes, elements, rigid = mesh(kind)
    members = {n for e in rigid for n in elements[e-1]}
    nstruct = sum(map(len, elements))
    assert len(arrays["THICKNESS"]) == len(arrays["NODE"])
    for i, (h,) in enumerate(arrays["THICKNESS"]):
        assert math.isnan(h) if kind == "C3D8" or i >= nstruct else (
            math.isfinite(h) and math.isclose(h, 0.1, rel_tol=1.e-6)
        ), (job, "THICKNESS", i, h)
    max_error = 0.0
    free_error = 0.0
    values = {}
    for i, (label,) in enumerate(arrays["NODE"]):
        if not 1 <= label <= len(nodes):
            continue
        expected = motion(nodes[label-1], nonlinear)
        values[label] = arrays["U"][i]
        for actual, target in zip(arrays["U"][i], expected):
            assert math.isfinite(actual)
            if not loaded or label in members:
                max_error = max(max_error, abs(actual-target))
            else:
                free_error = max(free_error, abs(actual-target))
        if kind != "C3D8":
            assert all(math.isfinite(v) and
                       ((loaded and label not in members) or abs(v-w) < 2.e-5)
                       for v, w in zip(arrays["ROTATION"][i], ROTATION))
    assert max_error < 2.e-5, (job, max_error)
    fields = ("S",) if kind == "C3D8" else ("S_TOP", "S_BOT")
    assert all(math.isfinite(v) for field in fields
               for row in arrays[field][:nstruct] for v in row)
    stress = [v for field in fields for row in arrays[field] for v in row
              if math.isfinite(v)]
    assert stress
    if loaded:
        assert free_error > 1.e-6, (job, "Flexible nodes were constrained")
        assert max(map(abs, stress)) > 0.02, (job, "Missing loaded response")
    else:
        assert max(map(abs, stress)) < 0.02, (job, max(map(abs, stress)))
    return {"job": job, "max_motion_error": max_error,
            "max_stress": max(map(abs, stress)), "frames": len(frames),
            "displacements": values}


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
        temporary = tempfile.TemporaryDirectory(prefix="ccx-rigid-",
                    dir=approved if approved.is_dir() else None)
        work = Path(temporary.name)
    if args.diagnostics == "unavailable":
        print("LIMITATION: nonlinear JSONL diagnostics unavailable in this build")
    records = []
    for kind in ("C3D8", "S3", "S4"):
        for nonlinear in (False, True):
            for selection in ("nodes", "elements", "generated"):
                for interface in ("ref", "rot"):
                    record = solve(exe, work, kind, nonlinear, selection,
                                   interface, args.diagnostics)
                    records.append(record)
                    print("PASS", record["job"])
            baseline = None
            for selection in ("nodes", "elements", "generated"):
                record = solve(exe, work, kind, nonlinear, selection, "ref",
                               args.diagnostics, loaded=True)
                values = record["displacements"]
                if baseline is not None:
                    assert values.keys() == baseline.keys()
                    assert all(math.isclose(a, b, rel_tol=2.e-5, abs_tol=2.e-6)
                               for node in values for a, b in zip(values[node], baseline[node]))
                baseline = values
                records.append(record)
                print("PASS", record["job"], "flexible neighbor / ELSET comparison")
        record = solve(exe, work, kind, True, "nodes", "ref",
                       args.diagnostics, transition=True)
        records.append(record)
        print("PASS", record["job"])
    for nonlinear in (False, True):
        for selection in ("nodes", "elements", "generated"):
            records.append(solve(exe, work, "S4", nonlinear, selection, "ref",
                                 args.diagnostics, expanded=True))
            print("PASS", records[-1]["job"], "expanded shells")
    for interface in ("ref", "rot"):
        record = solve(exe, work, "C3D8", False, "nodes", interface,
                       args.diagnostics, iterative=True)
        records.append(record)
        print("PASS", record["job"], "NLGEOM off with material iterations")
    report = {"executable": str(exe), "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
              "nonlinear_diagnostics": args.diagnostics, "passed": records}
    (work / "validation.json").write_text(json.dumps(report, indent=2))
    print(f"PASS: {len(records)} rigid-body checks")
    if temporary:
        temporary.cleanup()


if __name__ == "__main__":
    main()
