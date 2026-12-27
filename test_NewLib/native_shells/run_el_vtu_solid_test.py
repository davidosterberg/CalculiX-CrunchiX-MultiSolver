#!/usr/bin/env python3
"""Check *EL VTU for solids, alone and together with shells.

* For all solid types the nodal means S_AVG, E_AVG are those of the .frd file,
  and equal to the mean of the element values S, E at the node; the latter show
  the jumps between elements, which become smaller in a finer mesh.
* At the interface of two materials every side has its own mean.
* Thermal strain, NLGEOM and eigenmodes.
* One file with solids, S4 layups and expanded S8R shells.
"""

from __future__ import annotations

import argparse
import math
import tempfile
from pathlib import Path

from run_native_lamina_test import check, solve
from run_native_laminate_test import frd_blocks, read_vtu

TETS = ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))
EDGES = {
    4: ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)),
    6: ((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)),
    8: ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)),
}
VTK = {"C3D4": 10, "C3D6": 13, "C3D8": 12, "C3D8R": 12, "C3D8I": 12, "C3D10": 24, "C3D10T": 24, "C3D15": 26,
       "C3D20": 25, "C3D20R": 25}


def mesh(kind: str, n: int = 1) -> tuple[list[list[float]], list[tuple[int, ...]]]:
    """Bar 4 x 1 x 1 with a taper and slightly moved inner nodes."""
    nx, ny, nz = 4 * n, 2 * n, 2 * n
    points = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                x, y, z = 4 * i / nx, j / ny - 0.5, k / nz - 0.5
                s = 1 - 0.1 * x
                points.append([x + 0.04 * math.sin(5 * y + 3 * z) * (0 < i < nx), s * y, s * z])

    def node(i: int, j: int, k: int) -> int:
        return i + (nx + 1) * (j + (ny + 1) * k) + 1

    corners = {"C3D4": 4, "C3D10": 4, "C3D10T": 4, "C3D6": 6, "C3D15": 6}.get(kind, 8)
    elements: list[tuple[int, ...]] = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                h = [node(i + a, j + b, k + c) for c in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
                if corners == 4:
                    elements += [tuple(h[v] for v in t) for t in TETS]
                elif corners == 6:
                    elements += [(h[0], h[1], h[2], h[4], h[5], h[6]), (h[0], h[2], h[3], h[4], h[6], h[7])]
                else:
                    elements.append(tuple(h))
    if kind in ("C3D10", "C3D10T", "C3D15", "C3D20", "C3D20R"):
        middle: dict[tuple[int, int], int] = {}
        full = []
        for e in elements:
            extra = []
            for a, b in EDGES[corners]:
                key = (min(e[a], e[b]), max(e[a], e[b]))
                if key not in middle:
                    points.append([(p + q) / 2 for p, q in zip(points[key[0] - 1], points[key[1] - 1])])
                    middle[key] = len(points)
                extra.append(middle[key])
            full.append(e + tuple(extra))
        elements = full
    return points, elements


def element_lines(kind: str, name: str, group: list[tuple[int, ...]], start: int) -> list[str]:
    lines = [f"*ELEMENT,TYPE={kind},ELSET={name}"]
    for k, e in enumerate(group):
        text = [str(v) for v in (start + k,) + e]
        lines += [",".join(text[:11]) + ("," if len(text) > 11 else "")] + ([",".join(text[11:])] if len(text) > 11 else [])
    return lines


def deck(kind: str, n: int = 1, two: bool = False) -> tuple[list[str], list[list[float]], list[tuple[int, ...]]]:
    points, elements = mesh(kind, n)
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.14g}" for v in p) for i, p in enumerate(points)]
    first = [e for e in elements if sum(points[v - 1][0] for v in e) / len(e) < 2.0]
    other = [e for e in elements if e not in first]
    lines += element_lines(kind, "A", first, 1) + element_lines(kind, "B", other, len(first) + 1)
    lines += ["*MATERIAL,NAME=MA", "*ELASTIC", "70000.,0.3", "*EXPANSION", "2e-5", "*DENSITY", "2.7e-9"]
    lines += ["*MATERIAL,NAME=MB", "*ELASTIC", "7000.,0.35", "*DENSITY", "2.7e-9"]
    lines += ["*SOLID SECTION,ELSET=A,MATERIAL=MA", f"*SOLID SECTION,ELSET=B,MATERIAL={'MB' if two else 'MA'}"]
    lines += ["*BOUNDARY"] + [f"{i + 1},1,3" for i, p in enumerate(points) if p[0] == 0.0]
    return lines, points, first + other


def load(points: list[list[float]]) -> list[str]:
    tip = [i + 1 for i, p in enumerate(points) if p[0] == 4.0]
    return ["*CLOAD"] + [f"{n},3,{10 / len(tip):.12g}" for n in tip] + [f"{n},2,{4 / len(tip):.12g}" for n in tip]


OUTPUT = ["*NODE FILE", "U", "*EL FILE", "S,E", "*EL VTU", "S,E", "*END STEP"]


def rows(data: dict, name: str) -> list[tuple]:
    parts, values = data[name]
    return [values[k:k + parts] for k in range(0, len(values), parts)]


def against_frd(folder: Path, job: str, frame: int = 1) -> tuple[float, float, float, dict]:
    """Error of the means against .frd and against the element values, and the
    largest jump of the element values, all divided by the largest stress.
    The last frame of the .frd file is used."""
    data, _ = read_vtu(folder / f"{job}_elements.{frame}.vtu")
    frd = frd_blocks(folder / f"{job}.frd")
    nodes = data["NODE"][1]
    file_error = mean_error = jump = 0.0
    for name, block in (("S", "STRESS"), ("E", "TOSTRAIN")):
        single, mean = rows(data, name), rows(data, name + "_AVG")
        size = max(abs(v) for r in mean for v in r)
        groups: dict[int, list[tuple]] = {}
        for node, value in zip(nodes, single):
            groups.setdefault(node, []).append(value)
        for node, value in zip(nodes, mean):
            file_error = max(file_error, *(abs(a - b) / size for a, b in zip(value, frd[block][node])))
            group = groups[node]
            mean_error = max(mean_error, *(abs(sum(g[c] for g in group) / len(group) - value[c]) / size for c in range(6)))
            if name == "S":
                jump = max(jump, *(abs(g[c] - value[c]) / size for g in group for c in range(6)))
    return file_error, mean_error, jump, data


def types(exe: Path, folder: Path) -> None:
    for kind in VTK:
        lines, points, elements = deck(kind)
        solve(exe, folder, "types", lines + ["*STEP", "*STATIC"] + load(points) + OUTPUT)
        file_error, mean_error, jump, data = against_frd(folder, "types")
        t = rows(data, "S_AVG")[7]
        mises = math.sqrt(0.5 * ((t[0] - t[1])**2 + (t[1] - t[2])**2 + (t[2] - t[0])**2) + 3 * sum(v * v for v in t[3:]))
        nodes = [n for e in elements for n in e]
        good = list(data["NODE"][1]) == nodes and data["types"][1] == (VTK[kind],) * len(elements)
        good &= all(abs(a - b) < 1e-6 for r, n in zip(rows(data, "points"), nodes) for a, b in zip(r, points[n - 1]))
        good &= abs(data["S_AVG_MISES"][1][7] / mises - 1) < 1e-5 and "ROTATION" not in data and "S_BOT" not in data
        check(good and file_error < 2e-5 and mean_error < 1e-5 and jump > 1e-3,
              f"{kind}: nodal means against .frd {file_error:.1e}, against the element values {mean_error:.1e}; "
              f"largest jump {jump:.0%}")


def refinement(exe: Path, folder: Path) -> None:
    for kind in ("C3D8", "C3D10"):
        jumps = []
        for n in (1, 2, 4):
            lines, points, _ = deck(kind, n)
            solve(exe, folder, "fine", lines + ["*STEP", "*STATIC"] + load(points) + ["*EL VTU,ELSET=A", "S", "*END STEP"])
            data, _ = read_vtu(folder / "fine_A.1.vtu")
            # away from the clamp, where the stress is singular
            values = [(abs(a - b), b) for a, b, p in zip(data["S_MISES"][1], data["S_AVG_MISES"][1], rows(data, "points"))
                      if 1.0 <= p[0] <= 1.5]
            jumps.append(max(v[0] for v in values) / max(v[1] for v in values))
        check(jumps[0] > jumps[1] > jumps[2] and jumps[2] < 0.6 * jumps[0],
              f"{kind}: largest difference of S_MISES and S_AVG_MISES {jumps[0]:.1%}, {jumps[1]:.1%}, {jumps[2]:.1%} "
              "in three meshes")


def materials(exe: Path, folder: Path) -> None:
    lines, points, elements = deck("C3D20R", 1, True)
    solve(exe, folder, "two", lines + ["*STEP", "*STATIC"] + load(points) + OUTPUT)
    data, _ = read_vtu(folder / "two_elements.1.vtu")
    half = len(elements) // 2
    side = [int(k >= half) for k, e in enumerate(elements) for _ in e]
    single, mean = rows(data, "S"), rows(data, "S_AVG")
    size = max(abs(v) for r in mean for v in r)
    groups: dict[tuple[int, int], list[tuple]] = {}
    for key, value in zip(zip(data["NODE"][1], side), single):
        groups.setdefault(key, []).append(value)
    error = max(abs(sum(g[c] for g in groups[key]) / len(groups[key]) - value[c]) / size
                for key, value in zip(zip(data["NODE"][1], side), mean) for c in range(6))
    shared = {n for n, s in groups if s == 0} & {n for n, s in groups if s == 1}
    means = {key: value for key, value in zip(zip(data["NODE"][1], side), mean)}
    jump = max(abs(means[n, 0][c] - means[n, 1][c]) / size for n in shared for c in range(6))
    check(error < 1e-5 and len(shared) > 4 and jump > 0.05,
          f"two materials: means per material, error {error:.1e}, jump at the interface {jump:.0%}")


def steps(exe: Path, folder: Path) -> None:
    lines, points, _ = deck("C3D10")
    solve(exe, folder, "heat", lines + ["*INITIAL CONDITIONS,TYPE=TEMPERATURE", "N,0.", "*STEP", "*STATIC",
                                       "*TEMPERATURE", "N,100."] + load(points) + OUTPUT)
    file_error, mean_error, _, _ = against_frd(folder, "heat")
    check(file_error < 2e-5 and mean_error < 1e-5, f"thermal load: total strain and stress as in .frd, {file_error:.1e}")
    lines, points, _ = deck("C3D8I")
    big = [",".join(r.split(",")[:2] + [repr(100 * float(r.split(",")[2]))]) if r[0] != "*" else r for r in load(points)]
    solve(exe, folder, "large", lines + ["*STEP,NLGEOM", "*STATIC", "1.,1."] + big + OUTPUT)
    file_error, mean_error, _, _ = against_frd(folder, "large")
    check(file_error < 2e-5 and mean_error < 1e-5, f"NLGEOM: as in .frd, {file_error:.1e}")
    solve(exe, folder, "modes", lines + ["*STEP", "*FREQUENCY", "2"] + OUTPUT)
    file_error, mean_error, _, _ = against_frd(folder, "modes", 2)
    check(file_error < 2e-5 and mean_error < 1e-5,
          f"eigenmodes: as in .frd, {file_error:.1e}")


def mixed(exe: Path, folder: Path) -> None:
    lines, points, elements = deck("C3D20R")
    n, e = len(points), len(elements)
    more = [[x, 3.0 + y, 0.0] for y in (0.0, 1.0) for x in (0.0, 1.0, 2.0)]
    more += [[x, 5.0 + y, 0.0] for x, y in ((0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5))]
    k = next(i for i, line in enumerate(lines) if line.startswith("*ELEMENT"))
    lines[k:k] = [f"{n + i + 1}," + ",".join(map(str, p)) for i, p in enumerate(more)]
    k = next(i for i, line in enumerate(lines) if line.startswith("*MATERIAL"))
    lines[k:k] = element_lines("S4", "PLATE", [(n + 1, n + 2, n + 5, n + 4), (n + 2, n + 3, n + 6, n + 5)], e + 1) + \
        element_lines("S8R", "OLD", [tuple(range(n + 7, n + 15))], e + 3)
    k = lines.index("*BOUNDARY")
    lines[k:k] = ["*SHELL SECTION,ELSET=PLATE,COMPOSITE,FORM=MITC4+", "0.1,,MA", "0.2,,MB", "0.1,,MA",
                  "*SHELL SECTION,ELSET=OLD,MATERIAL=MA", "0.1", "*ELSET,ELSET=BOTH", "A,PLATE"]
    lines += [f"{n + 1},1,6", f"{n + 4},1,6", f"{n + 7},1,6", f"{n + 10},1,6", f"{n + 14},1,6"]
    extra = [f"{n + 3},3,1.", f"{n + 9},3,1."]
    out = OUTPUT[:-1] + ["*EL VTU,ELSET=BOTH", "S,URMAX", "*END STEP"]
    solve(exe, folder, "mixed", lines + ["*STEP", "*STATIC"] + load(points) + extra + out)
    data, _ = read_vtu(folder / "mixed_elements.1.vtu")
    both, _ = read_vtu(folder / "mixed_BOTH.1.vtu")
    solid = 20 * e
    good = data["types"][1] == (25,) * e + (9, 9, 25) and data["NPLIES"][1] == (0,) * e + (3, 3, 0)
    good &= all(math.isnan(v) for r in rows(data, "S_PLY002")[:solid] + rows(data, "ROTATION")[:solid] for v in r)
    good &= not any(math.isnan(v) for r in rows(data, "S")[:solid] + rows(data, "S_AVG")[:solid] for v in r)
    good &= all(math.isnan(v) for r in rows(data, "S")[solid:solid + 8] for v in r)
    good &= not any(math.isnan(v) for r in rows(data, "S_PLY002")[solid:solid + 8] for v in r)
    good &= not any(math.isnan(v) for r in rows(data, "S")[solid + 8:] for v in r)
    good &= set(both["ELEMENT"][1]) == set(range(1, e // 2 + 1)) | {e + 1, e + 2}
    check(good, "one file with solids, a layup on S4 and an expanded S8R; element set with solids and shells")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-vtu-") as temp:
        folder = Path(temp)
        types(exe, folder)
        refinement(exe, folder)
        materials(exe, folder)
        steps(exe, folder)
        mixed(exe, folder)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
