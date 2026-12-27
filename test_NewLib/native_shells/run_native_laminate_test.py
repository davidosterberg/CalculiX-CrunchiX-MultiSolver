#!/usr/bin/env python3
"""Check *SHELL SECTION, COMPOSITE on native S3 shells.

* One ply split into three layers gives the result of the single ply.
* Simply supported cross-ply plates, also unsymmetric (bending-stretching
  coupling), in bending and buckling against the series solution of
  first-order shear theory. The transverse shear stiffness of the reference is
  integrated numerically here, independent of the solver.
* A sandwich cantilever with a soft core against a fine plane-stress mesh.
* An unsymmetric [45/0/-30] strip with layers of different density against
  S8R: same input, linear, NLGEOM and eigenfrequencies.
* Stresses and strains per layer in material axes: against S8R, unchanged when the
  shell turns by 90 degrees, and the interlaminar shear stress of a beam.
* A layer without orientation uses that of the *SHELL SECTION card.
"""

from __future__ import annotations

import argparse
import math
import re
import tempfile
from pathlib import Path

from run_native_lamina_test import FORM, PLY, Vector, check, compare, grid, material, run, solve, table

Layer = tuple[float, str, float]  # thickness, material, angle in degrees
AXES = {0.0: "R0", 90.0: "R90", 45.0: "R45", -30.0: "RM30"}


def deck(kind: str, points: list[Vector], elements: list[tuple[int, ...]], layers: list[Layer],
         offset: float = 0.0) -> list[str]:
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.14g}" for v in p) for i, p in enumerate(points)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{i + 1}," + ",".join(map(str, e)) for i, e in enumerate(elements)]
    for name, density in (("PLY", 1.6e-9), ("HEAVY", 6.4e-9)):
        text = material(PLY)
        lines += [text[0].replace("NAME=M", f"NAME={name}")] + text[1:-1] + [f"{density}"]
    for angle, name in AXES.items():
        c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        lines += [f"*ORIENTATION,NAME={name}", f"{c:.14g},{s:.14g},0.,{-s:.14g},{c:.14g},0."]
    lines += [f"*SHELL SECTION,ELSET=E,COMPOSITE,OFFSET={offset}{FORM[kind]}"]
    return lines + [f"{t},,{name},{AXES[angle]}" for t, name, angle in layers]


def solve3(a: list[Vector], b: Vector) -> Vector:
    """Solve a small dense system."""
    n = len(b)
    m = [row[:] + [v] for row, v in zip(a, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[p] = m[p], m[i]
        for r in range(n):
            if r != i:
                f = m[r][i] / m[i][i]
                m[r] = [x - f * y for x, y in zip(m[r], m[i])]
    return [m[i][n] / m[i][i] for i in range(n)]


class CrossPly:
    """Laminate of 0 and 90 degree plies; x and y decouple in shear."""

    def __init__(self, layers: list[Layer]) -> None:
        e1, e2, _, nu12, _, _, g12, g13, g23 = PLY
        d = 1 - nu12**2 * e2 / e1
        h = sum(t for t, _, _ in layers)
        self.a = [[0.0] * 3 for _ in range(4)]  # 11, 22, 12, 66 times A, B, D
        plies, z = [], -h / 2
        for t, _, angle in layers:
            q = [e1 / d, e2 / d, nu12 * e2 / d, g12]
            g = [g13, g23]
            if angle == 90.0:
                q[0], q[1] = q[1], q[0]
                g.reverse()
            for i in range(4):
                for k in range(3):
                    self.a[i][k] += q[i] * ((z + t) ** (k + 1) - z ** (k + 1)) / (k + 1)
            plies.append((z, z + t, q, g))
            z += t
        (a11, b11, d11), (a22, b22, d22), (a12, b12, d12), _ = self.a
        full = [[a11, a12, b11, b12], [a12, a22, b12, b22], [b11, b12, d11, d12], [b12, b22, d12, d22]]
        self.shear = []
        for i in range(2):
            e = solve3(full, [0.0, 0.0, 1.0 - i, float(i)])
            tau = energy = 0.0
            for z0, z1, q, g in plies:
                n = 2000
                for k in range(n):
                    dz = (z1 - z0) / n
                    zm = z0 + (k + 0.5) * dz
                    ex, ey = e[0] + zm * e[2], e[1] + zm * e[3]
                    slope = q[i] * (ey if i else ex) + q[2] * (ex if i else ey)
                    energy += (tau - slope * dz / 2) ** 2 / g[i] * dz
                    tau -= slope * dz
            self.shear.append(1 / energy)

    def stiffness(self, a: float, b: float, m: int, n: int) -> float:
        """Load per deflection amplitude of mode (m,n)."""
        x, y = m * math.pi / a, n * math.pi / b
        (a11, b11, d11), (a22, b22, d22), (a12, b12, d12), (a66, b66, d66) = self.a
        s1, s2 = self.shear
        k = [[a11 * x * x + a66 * y * y, (a12 + a66) * x * y, b11 * x * x + b66 * y * y, (b12 + b66) * x * y],
             [0.0, a66 * x * x + a22 * y * y, (b12 + b66) * x * y, b66 * x * x + b22 * y * y],
             [0.0, 0.0, d11 * x * x + d66 * y * y + s1, (d12 + d66) * x * y],
             [0.0, 0.0, 0.0, d66 * x * x + d22 * y * y + s2]]
        for i in range(4):
            for j in range(i):
                k[i][j] = k[j][i]
        r = [0.0, 0.0, s1 * x, s2 * y]
        u = solve3(k, r)
        return s1 * x * x + s2 * y * y - sum(p * q for p, q in zip(r, u))


def plate(exe: Path, folder: Path, name: str, layers: list[Layer], buckling: bool) -> None:
    kind, a, b, nx, ny = "S3", 10.0, 8.0, 40, 32
    points, elements = grid(kind, nx, ny, a, b)
    base = deck(kind, points, elements, layers) + ["*BOUNDARY"]
    for k, (x, y, _) in enumerate(points):
        if x in (0.0, a):
            base += [f"{k + 1},{d}" for d in ((3, 4) if buckling else (2, 3, 4))]
        if y in (0.0, b):
            base += [f"{k + 1},{d}" for d in ((3, 5) if buckling else (1, 3, 5))]
        if buckling and x == 0.0:
            base.append(f"{k + 1},1")
    if buckling:
        base.append("1,2")
    theory = CrossPly(layers)
    if buckling:
        lines = base + ["*STEP", "*BUCKLE", "4", "*CLOAD"]
        lines += [f"{(nx + 1) * (j + 1)},1,{-b / ny * (0.5 if j in (0, ny) else 1.0):.12g}" for j in range(ny + 1)]
        dat = solve(exe, folder, f"buckle_{name}", lines + ["*END STEP"])
        value = float(re.search(r"\n\s+1\s+([\d.E+-]+)", dat[dat.index("B U C K L I N G"):]).group(1))
        exact = min(theory.stiffness(a, b, m, n) / (m * math.pi / a) ** 2 for m in range(1, 7) for n in range(1, 7))
    else:
        dat = solve(exe, folder, f"plate_{name}",
                    base + ["*STEP", "*STATIC", "*DLOAD", "E,P1,1.", "*NODE PRINT,NSET=N", "U", "*END STEP"])
        value = abs(table(dat, "displacements")[1 + nx // 2 + (nx + 1) * (ny // 2)][2])
        exact = sum(16 / (math.pi**2 * m * n) / theory.stiffness(a, b, m, n)
                    * math.sin(m * math.pi / 2) * math.sin(n * math.pi / 2)
                    for m in range(1, 40, 2) for n in range(1, 40, 2))
    check(abs(value / exact - 1) < 0.01,
          f"S3 plate {name}: {'buckling load' if buckling else 'deflection'} / series solution {value / exact:.4f}")


def sandwich(exe: Path, folder: Path) -> None:
    """Unequal skins; tip load; reference CPS8 mesh resolving the layers.

    The 5/6 rule for the mean shear modulus would give 0.62 of the deflection.
    Shorter beams are stiffer in the solid mesh, because thick skins bend
    separately from the core near the clamp, which shell theory excludes."""
    length, skins, core = 200.0, (1.0, 0.5), 10.0
    elastic = {"SKIN": (70000.0, 0.3), "CORE": (70.0, 0.3)}
    materials = []
    for name, (e, nu) in elastic.items():
        materials += [f"*MATERIAL,NAME={name}", "*ELASTIC", f"{e},{nu}"]
    points, elements = grid("S3", 50, 1, length, 2.0)
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.12g}" for v in p) for i, p in enumerate(points)]
    lines += ["*ELEMENT,TYPE=S3,ELSET=E"] + [f"{i + 1}," + ",".join(map(str, e)) for i, e in enumerate(elements)]
    lines += materials + ["*SHELL SECTION,ELSET=E,COMPOSITE,FORM=MITC3+", f"{skins[0]},,SKIN", f"{core},,CORE",
                          f"{skins[1]},,SKIN", "*BOUNDARY", "1,1,6", "52,1,6",
                          "*STEP", "*STATIC", "*CLOAD", "51,3,1.", "102,3,1.", "*NODE PRINT,NSET=N", "U", "*END STEP"]
    shell = table(solve(exe, folder, "sandwich_shell", lines), "displacements")
    shell_tip = (shell[51][2] + shell[102][2]) / 2

    heights = [skins[0] * k / 2 for k in range(2)] + [skins[0] + core * k / 8 for k in range(8)]
    heights += [skins[0] + core + skins[1] * k / 2 for k in range(3)]
    ny, nx = len(heights) - 1, 200
    ids, nodes, sets = {}, [], {"SKIN": [], "CORE": []}
    for j in range(2 * ny + 1):
        y = heights[j // 2] if j % 2 == 0 else (heights[j // 2] + heights[j // 2 + 1]) / 2
        for i in range(2 * nx + 1):
            if not (i % 2 and j % 2):
                nodes.append((length * i / 2 / nx, y))
                ids[i, j] = len(nodes)
    for j in range(ny):
        name = "SKIN" if heights[j] < skins[0] - 1e-9 or heights[j] > skins[0] + core - 1e-9 else "CORE"
        for i in range(nx):
            sets[name].append([ids[2 * i + p, 2 * j + q] for p, q in
                               ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))])
    lines = ["*NODE,NSET=N"] + [f"{i + 1},{x:.12g},{y:.12g},0." for i, (x, y) in enumerate(nodes)]
    number = 0
    for name, group in sets.items():
        lines.append(f"*ELEMENT,TYPE=CPS8,ELSET=E{name}")
        for e in group:
            number += 1
            lines.append(f"{number}," + ",".join(map(str, e)))
    lines += materials
    for name in sets:
        lines += [f"*SOLID SECTION,ELSET=E{name},MATERIAL={name}", "2."]
    lines += ["*BOUNDARY"] + [f"{n},1,2" for (i, _), n in ids.items() if i == 0]
    tip = [n for (i, _), n in ids.items() if i == 2 * nx]
    lines += ["*STEP", "*STATIC", "*CLOAD"] + [f"{n},2,{2 / len(tip):.12g}" for n in tip]
    lines += ["*NODE PRINT,NSET=N", "U", "*END STEP"]
    solid = table(solve(exe, folder, "sandwich_solid", lines), "displacements")
    solid_tip = solid[ids[2 * nx, 2 * (ny // 2)]][1]
    check(abs(shell_tip / solid_tip - 1) < 0.02,
          f"S3 sandwich with soft core: tip deflection {shell_tip:.4g}, ratio to plane-stress mesh "
          f"{shell_tip / solid_tip:.4f}")


def strip(exe: Path, folder: Path, kind: str, layers: list[Layer], step: str, offset: float = 0.0) -> Vector:
    length, width, nx, ny = 50.0, 10.0, 40, 8
    points, elements = grid(kind, nx, ny, length, width)
    if kind == "S8R":
        nx, ny, ids, points = 20, 4, {}, []
        for j in range(2 * ny + 1):
            for i in range(2 * nx + 1):
                if not (i % 2 and j % 2):
                    points.append([length * i / 2 / nx, width * j / 2 / ny, 0.0])
                    ids[i, j] = len(points)
        elements = [tuple(ids[i + p, j + q] for p, q in
                          ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)))
                    for j in range(0, 2 * ny, 2) for i in range(0, 2 * nx, 2)]
    lines = deck(kind, points, elements, layers, offset) + ["*BOUNDARY"]
    lines += [f"{k + 1},1,6" for k, p in enumerate(points) if p[0] == 0.0]
    job = f"strip_{kind}_{step}_{len(layers)}".replace("*", "")
    if step == "FREQUENCY":
        dat = solve(exe, folder, job, lines + ["*STEP", "*FREQUENCY", "4", "*END STEP"])
        rows = re.findall(r"\n\s+\d+\s+[\d.E+-]+\s+[\d.E+-]+\s+([\d.E+-]+)", dat[dat.index("E I G E N V A L U E"):])
        return [float(v) for v in rows[:4]]
    nlgeom = step == "NLGEOM"
    lines += ["*STEP,NLGEOM,INC=200" if nlgeom else "*STEP", "*STATIC", "0.1,1.,1e-5,0.1" if nlgeom else "1.,1."]
    tip = [k + 1 for k, p in enumerate(points) if p[0] == length]
    weights = [(4.0 if k % 2 else 2.0) if kind == "S8R" else 1.0 for k in range(len(tip))]
    weights[0] /= 2
    weights[-1] /= 2
    lines += ["*CLOAD"] + [f"{n},3,{6 * w / sum(weights):.12g}" for n, w in zip(tip, weights)]
    lines += ["*NODE PRINT,NSET=N,FREQUENCY=1000", "U", "*END STEP"]
    u = table(solve(exe, folder, job, lines), "displacements")
    return u[tip[0]][:3] + u[tip[-1]][:3]


def layer_rows(dat: str, title: str) -> dict[tuple[int, int], Vector]:
    """Printed section points, without the orientation name."""
    rows = {}
    for line in dat[dat.rindex(title):].splitlines()[2:]:
        f = line.split()
        if len(f) < 8:
            break
        rows[int(f[0]), int(f[1])] = [float(v) for v in f[2:8]]
    return rows


def layer_stress(exe: Path, folder: Path) -> None:
    layup = [(0.15, "PLY", 45.0), (0.2, "PLY", 0.0), (0.15, "PLY", -30.0)]
    means = {}
    for kind in ("S3", "S8R"):
        nx, ny = 40, 8
        points, elements = grid(kind, nx, ny, 50.0, 10.0)
        if kind == "S8R":
            ids, points = {}, []
            for j in range(2 * ny + 1):
                for i in range(2 * nx + 1):
                    if not (i % 2 and j % 2):
                        points.append([25.0 * i / nx, 5.0 * j / ny, 0.0])
                        ids[i, j] = len(points)
            elements = [tuple(ids[i + p, j + q] for p, q in
                              ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)))
                        for j in range(0, 2 * ny, 2) for i in range(0, 2 * nx, 2)]
        middle = [k + 1 for k, e in enumerate(elements) if all(19.99 < points[n - 1][0] < 30.01 for n in e)]
        lines = deck(kind, points, elements, layup) + ["*ELSET,ELSET=MID"] + [str(k) for k in middle]
        lines += ["*BOUNDARY"] + [f"{k + 1},1,6" for k, p in enumerate(points) if p[0] == 0.0]
        tip = [k + 1 for k, p in enumerate(points) if p[0] == 50.0]
        weights = [(4.0 if k % 2 else 2.0) if kind == "S8R" else 1.0 for k in range(len(tip))]
        weights[0] /= 2
        weights[-1] /= 2
        lines += ["*STEP", "*STATIC", "*CLOAD"]
        lines += [f"{n},{d},{f * w / sum(weights):.10g}" for n, w in zip(tip, weights) for d, f in ((3, 1.0), (1, 50.0))]
        dat = solve(exe, folder, f"layers_{kind}", lines + ["*EL PRINT,ELSET=MID", "S,E", "*END STEP"])
        for title in ("stresses", "strains"):
            groups: dict[int, list[Vector]] = {}
            for (_, point), row in layer_rows(dat, f" {title} (elem").items():
                groups.setdefault((point - 1) // (6 if kind == "S3" else 8), []).append(row)
            means[kind, title] = [sum(r[c] for r in rows) / len(rows) for _, rows in sorted(groups.items())
                                  for c in (0, 1, 3)]
    for title in ("stresses", "strains"):
        a, b = means["S3", title], means["S8R", title]
        error = max(abs(p - q) for p, q in zip(a, b)) / max(map(abs, b))
        check(len(a) == len(b) == 9 and error < 0.01, f"S3 {title} per layer in material axes against S8R: {error:.1e}")


def turned_layers(exe: Path, folder: Path) -> None:
    """Stretch a laminate by 0.1%, without and with a turn of 90 degrees."""
    layup = [(0.03, "PLY", 45.0), (0.04, "PLY", -30.0), (0.03, "PLY", 45.0)]  # symmetric: no warping
    results, steps = [], 40
    for angle in (0.0, math.pi / 2):
        points, elements = grid("S3", 1, 1, 2.0, 1.0)
        lines = deck("S3", points, elements, layup)
        for name, f in (("C", lambda t: 1 - math.cos(angle * t)), ("S", lambda t: math.sin(angle * t)),
                        ("L", lambda t: t)):
            pairs = [f"{k / steps:.6g},{f(k / steps):.10g}" for k in range(steps + 1)]
            lines += [f"*AMPLITUDE,NAME={name}"] + [",".join(pairs[k:k + 4]) for k in range(0, steps + 1, 4)]
        x = [p[0] for p in points]
        lines += ["*STEP,NLGEOM,INC=100", "*STATIC,DIRECT", "0.05,1."]
        if angle:
            lines += ["*BOUNDARY,AMPLITUDE=C"] + [f"{n + 1},1,1,{-v}" for n, v in enumerate(x)]
            lines += ["*BOUNDARY,AMPLITUDE=S"] + [f"{n + 1},3,3,{-1.001 * v}" for n, v in enumerate(x)]
        else:
            lines += ["*BOUNDARY,AMPLITUDE=L"] + [f"{n + 1},1,1,{0.001 * v}" for n, v in enumerate(x)]
            lines += ["*BOUNDARY"] + [f"{n + 1},3,3" for n in range(4)]
        lines += ["*BOUNDARY"] + [f"{n + 1},5,5,{angle:.14g}" for n in range(4)]
        lines += ["1,2,2", "2,2,2", "1,4,4", "3,4,4", "1,6,6", "3,6,6"]
        dat = solve(exe, folder, f"turn_{int(angle)}", lines + ["*EL PRINT,ELSET=E,FREQUENCY=100", "S,E", "*END STEP"])
        results.append([v for title in (" stresses", " strains") for row in layer_rows(dat, title).values() for v in row])
    size = max(map(abs, results[0]))
    error = max(abs(a - b) for a, b in zip(*results)) / size
    check(len(results[0]) == 2 * 2 * 18 * 6 and size > 10 and error < 1e-4,
          f"S3 NLGEOM layer stresses follow the shell through 90 degrees: difference {error:.1e}")


def interlaminar_shear(exe: Path, folder: Path) -> None:
    points, elements = grid("S3", 40, 2, 20.0, 2.0)
    middle = [k + 1 for k, e in enumerate(elements) if all(7.9 < points[n - 1][0] < 12.1 for n in e)]
    lines = deck("S3", points, elements, [(0.1, "PLY", 0.0)] * 4) + ["*ELSET,ELSET=MID"] + [str(k) for k in middle]
    lines += ["*BOUNDARY", "1,1,6", "42,1,6", "83,1,6", "*STEP", "*STATIC", "*CLOAD", "41,3,.25", "82,3,.5", "123,3,.25",
              "*EL PRINT,ELSET=MID", "S", "*END STEP"]
    rows = layer_rows(solve(exe, folder, "interlaminar", lines), " stresses")
    value = []
    for layer in range(4):
        for side in (1, 0):
            group = [r[4] for (_, point), r in rows.items() if (point - 1) // 6 == layer and point % 2 == side]
            value.append(sum(group) / len(group) / (1.5 / (2.0 * 0.4)))
    exact = (0, 0.75, 0.75, 1, 1, 0.75, 0.75, 0)
    error = max(abs(a - b) for a, b in zip(value, exact))
    check(error < 0.01, f"S3 shear stress at the layer interfaces of a beam, parabolic: error {error:.1e}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-laminate-") as temp:
        folder = Path(temp)
        one = [(0.5, "PLY", 45.0)]
        three = [(0.1, "PLY", 45.0), (0.25, "PLY", 45.0), (0.15, "PLY", 45.0)]
        for step in ("LINEAR", "NLGEOM", "FREQUENCY"):
            a, b = (strip(exe, folder, "S3", layers, step, 0.5) for layers in (three, one))
            error = max(abs(p / q - 1) for p, q in zip(a, b) if abs(q) > 1e-6)
            check(error < 1e-5, f"S3 {step}: one ply split into three layers, difference {error:.1e}")
        plate(exe, folder, "0-90", [(0.4, "PLY", 0.0), (0.4, "PLY", 90.0)], False)
        plate(exe, folder, "90-0-0", [(0.4, "PLY", 90.0), (0.2, "PLY", 0.0), (0.4, "PLY", 0.0)], False)
        plate(exe, folder, "0-90-0", [(0.05, "PLY", 0.0), (0.1, "PLY", 90.0), (0.05, "PLY", 0.0)], True)
        sandwich(exe, folder)
        layup = [(0.15, "PLY", 45.0), (0.2, "HEAVY", 0.0), (0.15, "PLY", -30.0)]
        for step in ("LINEAR", "NLGEOM"):
            compare(f"S3 {step} [45/0/-30] strip against S8R", strip(exe, folder, "S3", layup, step),
                    strip(exe, folder, "S8R", layup, step), 0.02)
        a, b = (strip(exe, folder, kind, layup, "FREQUENCY") for kind in ("S3", "S8R"))
        error = max(abs(p / q - 1) for p, q in zip(a, b))
        check(error < 0.02, f"S3 [45/0/-30] strip, four frequencies against S8R: difference {error:.1e}")

        layer_stress(exe, folder)
        turned_layers(exe, folder)
        interlaminar_shear(exe, folder)

        points, elements = grid("S3", 4, 2, 4.0, 2.0)
        load = ["*BOUNDARY", "1,1,6", "6,1,6", "11,1,6", "*STEP", "*STATIC", "*CLOAD", "5,3,1.",
                "*NODE PRINT,NSET=N", "U", "*END STEP"]
        tips = []
        for second in ("R90", ""):
            lines = deck("S3", points, elements, [(0.1, "PLY", 0.0)])
            lines[-2] += ",ORIENTATION=R90"
            dat = solve(exe, folder, "default_axis", lines + [f"0.1,,PLY,{second}"] + load)
            tips.append(table(dat, "displacements")[5][2])
        check(tips[0] == tips[1], "S3 layer without orientation uses that of the section")
        ok, _, log = run(exe, folder, "s4", deck("S4", *grid("S4", 2, 2, 1.0, 1.0), three) + ["*STEP", "*STATIC",
                                                                                                "*END STEP"])
        check(not ok and "COMPOSITE" in log, "S4 COMPOSITE is rejected")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
