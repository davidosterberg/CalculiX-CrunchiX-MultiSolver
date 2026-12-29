#!/usr/bin/env python3
"""Check *SHELL SECTION, COMPOSITE on native S3 and S4 shells.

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
* *EL VTU: exact values per element in a model with a composite, an orthotropic
  and an isotropic shell and a solid, not averaged where layups meet; the .frd
  file has no stresses of the composite shell. File names, time series, element
  sets, frequency and buckling steps.
* A rotating strip (centrifugal load, OFFSET, layers of different density)
  against S8R: linear, NLGEOM and frequencies of the rotating, bent strip.
* Frequencies about an NLGEOM solution: unchanged by a rigid turn, the same in a
  second step and after a restart.
* Buckling: four loads of a column against S8R, unchanged by a rigid turn; a
  curved panel under pressure about NLGEOM solutions against S8R.
* A layer without orientation uses that of the *SHELL SECTION card.
"""

from __future__ import annotations

import argparse
import math
import re
import struct
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from run_native_lamina_test import FORM, PLY, Vector, check, compare, grid, material, run, solve, table

Layer = tuple[float, str, float]  # thickness, material, angle in degrees
CORNERS = {"S3": 3, "S4": 4, "S8R": 4}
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


def plate(exe: Path, folder: Path, kind: str, name: str, layers: list[Layer], buckling: bool) -> None:
    a, b, nx, ny = 10.0, 8.0, 40, 32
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
          f"{kind} plate {name}: {'buckling load' if buckling else 'deflection'} / series solution {value / exact:.4f}")


def sandwich(exe: Path, folder: Path, kind: str) -> None:
    """Unequal skins; tip load; reference CPS8 mesh resolving the layers.

    The 5/6 rule for the mean shear modulus would give 0.62 of the deflection.
    Shorter beams are stiffer in the solid mesh, because thick skins bend
    separately from the core near the clamp, which shell theory excludes."""
    length, skins, core = 200.0, (1.0, 0.5), 10.0
    elastic = {"SKIN": (70000.0, 0.3), "CORE": (70.0, 0.3)}
    materials = []
    for name, (e, nu) in elastic.items():
        materials += [f"*MATERIAL,NAME={name}", "*ELASTIC", f"{e},{nu}"]
    points, elements = grid(kind, 50, 1, length, 2.0)
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.12g}" for v in p) for i, p in enumerate(points)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"] + [f"{i + 1}," + ",".join(map(str, e)) for i, e in enumerate(elements)]
    lines += materials + [f"*SHELL SECTION,ELSET=E,COMPOSITE{FORM[kind]}", f"{skins[0]},,SKIN", f"{core},,CORE",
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
          f"{kind} sandwich with soft core: tip deflection {shell_tip:.4g}, ratio to plane-stress mesh "
          f"{shell_tip / solid_tip:.4f}")


def strip(exe: Path, folder: Path, kind: str, layers: list[Layer], step: str, offset: float = 0.0,
          spin: float = 0.0, force: float = 6.0, axis: float = -20.0) -> Vector:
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
    lines += ["*CLOAD"] + [f"{n},3,{force * w / sum(weights):.12g}" for n, w in zip(tip, weights)]
    if spin:
        lines += ["*DLOAD", f"E,CENTRIF,{spin},0.,0.,{axis},0.,1.,0."]
    lines += ["*NODE PRINT,NSET=N,FREQUENCY=1000", "U", "*END STEP"]
    if spin and nlgeom:
        lines += ["*STEP,PERTURBATION", "*FREQUENCY", "4", "*DLOAD", f"E,CENTRIF,{spin},0.,0.,{axis},0.,1.,0.", "*END STEP"]
    dat = solve(exe, folder, job, lines)
    u = table(dat.split("E I G E N V A L U E")[0], "displacements")
    if spin:  # S8R reports the in-plane displacement at the midsurface, not at the reference surface
        rows = re.findall(r"\n\s+\d+\s+[\d.E+-]+\s+[\d.E+-]+\s+([\d.E+-]+)", dat[dat.index("E I G E N V A L U E"):]) if nlgeom else []
        return [u[tip[0]][2], u[tip[-1]][2]] + [float(v) for v in rows[:4]]
    return u[tip[0]][:3] + u[tip[-1]][:3]


def frequencies(dat: str) -> list[Vector]:
    """Frequencies in Hz of every frequency step."""
    steps = dat.split("E I G E N V A L U E   O U T P U T")[1:]
    return [[float(v) for v in re.findall(r"\n\s+\d+\s+[\d.E+-]+\s+[\d.E+-]+\s+([\d.E+-]+)", s.split("P A R T I C I P A T I O N")[0])]
            for s in steps]


def preloaded_modes(exe: Path, folder: Path, kind: str) -> None:
    """Frequency steps about an NLGEOM solution."""
    points, elements = grid(kind, 16, 4, 20.0, 5.0)
    root = [k + 1 for k, p in enumerate(points) if p[0] == 0.0]
    base = deck(kind, points, elements, [(0.3, "HEAVY", 0.0), (0.2, "PLY", 45.0)], 0.5)
    base += ["*BOUNDARY"] + [f"{n},1,6" for n in root]
    modes = ["*STEP,PERTURBATION", "*FREQUENCY", "5", "*END STEP"]
    flat = frequencies(solve(exe, folder, "flat", base + ["*STEP", "*FREQUENCY", "5", "*END STEP"]))[0]
    turn = ["*STEP,NLGEOM,INC=100", "*STATIC", "0.1,1.", "*BOUNDARY"] + [f"{n},5,5,1.2" for n in root]
    turned = frequencies(solve(exe, folder, "turned", base + turn + ["*END STEP"] + modes))[0]
    error = max(abs(a / b - 1) for a, b in zip(turned, flat))
    check(len(turned) == len(flat) == 5 and error < 3e-5,
          f"{kind} frequencies after a rigid turn by 69 degrees in an NLGEOM step: difference {error:.1e}")

    load = ["*STATIC", "0.1,1.", "*CLOAD"] + [f"{17 * (j + 1)},3,1." for j in range(5)]
    bent = ["*STEP,NLGEOM,INC=100"] + load
    first, second = frequencies(solve(exe, folder, "bent", base + bent + ["*END STEP"] + modes + modes))
    solve(exe, folder, "part", base + bent + ["*RESTART,WRITE", "*END STEP"])
    (folder / "again.rin").write_bytes((folder / "part.rout").read_bytes())
    (folder / "again.elstate").write_bytes((folder / "part.elstate").read_bytes())
    again = frequencies(solve(exe, folder, "again", ["*RESTART,READ"] + modes))[0]
    error = max(abs(a / b - 1) for other in (second, again) for a, b in zip(other, first))
    change = max(abs(a / b - 1) for a, b in zip(first, flat))
    check(len(again) == 5 and error < 1e-6 and change > 0.02,
          f"{kind} frequencies of the bent shell, second step and restart: difference {error:.1e}, "
          f"change by the preload {change:.0%}")


def factors(dat: str) -> list[list[float]]:
    """Buckling factors of every buckling step."""
    return [[float(v) for v in re.findall(r"\n\s+\d+\s+(-?[\d.E+-]+)[ \t]*(?=\n)", s)]
            for s in dat.split("B U C K L I N G   F A C T O R")[1:]]


def preloaded_buckling(exe: Path, folder: Path, kind: str) -> None:
    """Buckling of a column without preload, after a rigid turn, and of a
    curved panel under pressure about an NLGEOM solution."""
    layup = [(0.3, "HEAVY", 0.0), (0.2, "PLY", 45.0)]

    def column(shell: str, angle: float, offset: float, steps: int = 1) -> list[list[float]]:
        nx, ny = 32, 8
        points, elements = grid("S4" if shell == "S8R" else shell, nx, ny, 20.0, 5.0)
        if shell == "S8R":
            points, elements = quadratic(points, elements)
        root = [k + 1 for k, p in enumerate(points) if p[0] == 0.0]
        tip = sorted((k + 1 for k, p in enumerate(points) if p[0] == 20.0), key=lambda n: points[n - 1][1])
        weights = [(4.0 if k % 2 else 2.0) if shell == "S8R" else 1.0 for k in range(len(tip))]
        weights[0] /= 2
        weights[-1] /= 2
        co, si = math.cos(angle), math.sin(angle)
        lines = deck(shell, points, elements, layup, offset) + ["*BOUNDARY"] + [f"{n},1,6" for n in root]
        if angle:
            lines += ["*STEP,NLGEOM,INC=100", "*STATIC", "0.1,1.", "*BOUNDARY"] + [f"{n},5,5,{angle}" for n in root]
            lines += ["*END STEP"]
        for _ in range(steps):
            lines += ["*STEP,PERTURBATION" if angle else "*STEP", "*BUCKLE", "4", "*BOUNDARY"]
            lines += [f"{n},5,5,0." for n in root] + ["*CLOAD"]
            for n, w in zip(tip, weights):
                x, z = -w / sum(weights), 0.05 * w / sum(weights)
                lines += [f"{n},1,{x * co + z * si:.14g}", f"{n},3,{-x * si + z * co:.14g}"]
            lines += ["*END STEP"]
        return factors(solve(exe, folder, f"column_{shell}", lines))

    a, b = column(kind, 0.0, 0.0)[0], column("S8R", 0.0, 0.0)[0]
    error = max(abs(p / q - 1) for p, q in zip(a, b))
    check(len(a) == 4 and error < 0.015, f"{kind} column, four buckling loads against S8R: difference {error:.1e}")
    flat, turned = column(kind, 0.0, 0.5)[0], column(kind, 1.2, 0.5, 2)
    error = max(abs(p / q - 1) for step in turned for p, q in zip(step, flat))
    check(len(turned) == 2 and error < 1e-3,
          f"{kind} buckling loads after a rigid turn by 69 degrees, two steps: difference {error:.1e}")

    def panel(shell: str, preload: float) -> float:
        n, radius = 64 if shell != "S8R" else 24, 100.0
        flat_points, elements = grid("S4" if shell == "S8R" else shell, n * 5 // 8, n, radius, math.pi / 2)
        if shell == "S8R":
            flat_points, elements = quadratic(flat_points, elements)
        points = [[x, -radius * math.cos(a), radius * math.sin(a)] for x, a, _ in flat_points]
        edge = [k + 1 for k, (x, a, _) in enumerate(flat_points)
                if x in (0.0, radius) or min(a, math.pi / 2 - a) < 1e-9]
        lines = ["*NODE,NSET=N"] + [f"{k + 1}," + ",".join(f"{v:.14g}" for v in p) for k, p in enumerate(points)]
        lines += [f"*ELEMENT,TYPE={shell},ELSET=E"] + [f"{k + 1}," + ",".join(map(str, e)) for k, e in enumerate(elements)]
        lines += ["*MATERIAL,NAME=M", "*ELASTIC", "70000.,0.3", f"*SHELL SECTION,ELSET=E,MATERIAL=M{FORM[shell]}", "1.",
                  "*BOUNDARY"] + [f"{k},1,6" for k in edge]
        if preload:
            lines += ["*STEP,NLGEOM,INC=100", "*STATIC", "0.1,1.", "*DLOAD", f"E,P,{-preload}", "*END STEP"]
        lines += ["*STEP,PERTURBATION" if preload else "*STEP", "*BUCKLE", "4", "*DLOAD", "E,P,-1.", "*END STEP"]
        values = factors(solve(exe, folder, f"panel_{shell}", lines))[0]
        return min((v for v in values if v > 0), default=-1.0)

    for preload in (0.0, -0.55, 0.55):
        a, b = (panel(shell, preload) for shell in (kind, "S8R"))
        check(b > 0 and abs(a / b - 1) < 0.02, f"{kind} curved panel, pressure to buckling after a preload of {preload:g}: "
                                               f"{a:.4f}, S8R {b:.4f}")


def quadratic(points: list[Vector], quads: list[tuple[int, ...]]) -> tuple[list[Vector], list[tuple[int, ...]]]:
    """S8R mesh from an S4 mesh."""
    points, middle, elements = [p[:] for p in points], {}, []
    for q in quads:
        sides = []
        for a, b in zip(q, q[1:] + q[:1]):
            key = (min(a, b), max(a, b))
            if key not in middle:
                points.append([(u + v) / 2 for u, v in zip(points[a - 1], points[b - 1])])
                middle[key] = len(points)
            sides.append(middle[key])
        elements.append(tuple(q) + tuple(sides))
    return points, elements


def layer_rows(dat: str, title: str) -> dict[tuple[int, int], Vector]:
    """Printed section points, without the orientation name."""
    rows = {}
    for line in dat[dat.rindex(title):].splitlines()[2:]:
        f = line.split()
        if len(f) < 8:
            break
        rows[int(f[0]), int(f[1])] = [float(v) for v in f[2:8]]
    return rows


def layer_stress(exe: Path, folder: Path, shell: str) -> None:
    layup = [(0.15, "PLY", 45.0), (0.2, "PLY", 0.0), (0.15, "PLY", -30.0)]
    means = {}
    for kind in (shell, "S8R"):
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
                groups.setdefault((point - 1) // (2 * CORNERS[kind]), []).append(row)
            means[kind, title] = [sum(r[c] for r in rows) / len(rows) for _, rows in sorted(groups.items())
                                  for c in (0, 1, 3)]
    for title in ("stresses", "strains"):
        a, b = means[shell, title], means["S8R", title]
        error = max(abs(p - q) for p, q in zip(a, b)) / max(map(abs, b))
        check(len(a) == len(b) == 9 and error < 0.01, f"{shell} {title} per layer in material axes against S8R: {error:.1e}")


def turned_layers(exe: Path, folder: Path, kind: str) -> None:
    """Stretch a laminate by 0.1%, without and with a turn of 90 degrees."""
    layup = [(0.03, "PLY", 45.0), (0.04, "PLY", -30.0), (0.03, "PLY", 45.0)]  # symmetric: no warping
    results, steps = [], 40
    for angle in (0.0, math.pi / 2):
        points, elements = grid(kind, 1, 1, 2.0, 1.0)
        lines = deck(kind, points, elements, layup)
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
    check(len(results[0]) == 2 * len(elements) * 3 * 2 * CORNERS[kind] * 6 and size > 10 and error < 1e-4,
          f"{kind} NLGEOM layer stresses follow the shell through 90 degrees: difference {error:.1e}")


def interlaminar_shear(exe: Path, folder: Path, kind: str) -> None:
    points, elements = grid(kind, 40, 2, 20.0, 2.0)
    middle = [k + 1 for k, e in enumerate(elements) if all(7.9 < points[n - 1][0] < 12.1 for n in e)]
    lines = deck(kind, points, elements, [(0.1, "PLY", 0.0)] * 4) + ["*ELSET,ELSET=MID"] + [str(k) for k in middle]
    lines += ["*BOUNDARY", "1,1,6", "42,1,6", "83,1,6", "*STEP", "*STATIC", "*CLOAD", "41,3,.25", "82,3,.5", "123,3,.25",
              "*EL PRINT,ELSET=MID", "S", "*END STEP"]
    rows = layer_rows(solve(exe, folder, "interlaminar", lines), " stresses")
    value = []
    for layer in range(4):
        for side in (1, 0):
            group = [r[4] for (_, point), r in rows.items() if (point - 1) // (2 * CORNERS[kind]) == layer and point % 2 == side]
            value.append(sum(group) / len(group) / (1.5 / (2.0 * 0.4)))
    exact = (0, 0.75, 0.75, 1, 1, 0.75, 0.75, 0)
    error = max(abs(a - b) for a, b in zip(value, exact))
    check(error < 0.01, f"{kind} shear stress at the layer interfaces of a beam, parabolic: error {error:.1e}")


def frd_blocks(path: Path) -> dict[str, dict[int, Vector]]:
    """Data sets of an ascii .frd file with one result frame."""
    blocks: dict[str, dict[int, Vector]] = {}
    rows: dict[int, Vector] = {}
    node = 0
    for line in path.read_text().splitlines():
        if line.startswith(" -4"):
            rows = blocks[line.split()[1]] = {}
        elif line.startswith((" -1", " -2")) and blocks:
            values = [float(line[k:k + 12]) for k in range(13, len(line.rstrip()), 12)]
            if line.startswith(" -1"):
                node = int(line[3:13])
                rows[node] = values
            else:
                rows[node] += values
    return blocks


def read_vtu(path: Path) -> tuple[dict[str, tuple[int, tuple]], dict[str, str]]:
    """Arrays (components, values) by name and the component names by array."""
    raw = path.read_bytes()
    start = raw.index(b"_", raw.index(b"<AppendedData")) + 1
    head = ET.fromstring(raw[:raw.index(b"<AppendedData")] + b"</VTKFile>")
    codes = {"Float32": ("f", 4), "Int32": ("i", 4), "Int64": ("q", 8), "UInt8": ("B", 1)}
    arrays, names = {}, {}
    for item in head.iter("DataArray"):
        if item.get("format") != "appended":
            continue
        code, size = codes[item.get("type")]
        at = start + int(item.get("offset"))
        length = struct.unpack_from("<Q", raw, at)[0]
        name = item.get("Name", "points")
        parts = int(item.get("NumberOfComponents", "1"))
        arrays[name] = parts, struct.unpack_from(f"<{length // size}{code}", raw, at + 8)
        names[name] = " ".join(item.get(f"ComponentName{k}", "") for k in range(parts))
    end = max(start + int(i.get("offset")) for i in head.iter("DataArray") if i.get("format") == "appended")
    if raw[end + 8 + len(arrays["types"][1]):].strip()[:15] != b"</AppendedData>":
        raise AssertionError(f"{path.name}: size of the appended data is wrong")
    return arrays, names


def element_values(exe: Path, folder: Path, kind: str) -> None:
    corners = CORNERS[kind]
    half = 4 if kind == "S3" else 2  # elements of the composite and of the single ply
    first = 2 * half + 1  # isotropic S4
    e1, e2, _, nu12, _, _, g12, _, _ = PLY
    d = 1 - nu12**2 * e2 / e1
    points, elements = grid(kind, 6, 1, 6.0, 1.0)
    cube = [[10.0 + x, y, z] for z in (0.0, 1.0) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
    lines = deck(kind, points + cube, elements[:half], [(0.1, "PLY", 45.0), (0.2, "PLY", 0.0), (0.1, "PLY", -30.0)])
    k = next(i for i, line in enumerate(lines) if line.startswith("*MATERIAL"))
    lines[k:k] = ([f"*ELEMENT,TYPE={kind},ELSET=SINGLE"]
                  + [f"{n + 1}," + ",".join(map(str, elements[n])) for n in range(half, 2 * half)]
                  + ["*ELEMENT,TYPE=S4,ELSET=STEEL", f"{first},5,6,13,12", f"{first + 1},6,7,14,13",
                     "*ELEMENT,TYPE=C3D8,ELSET=SOLID", f"{first + 2},15,16,17,18,19,20,21,22", "*MATERIAL,NAME=IRON",
                     "*ELASTIC", "210000.,0.3"])
    lines += ["*SHELL SECTION,ELSET=SINGLE,MATERIAL=PLY,ORIENTATION=R90" + FORM[kind], "0.4",
              "*SHELL SECTION,ELSET=STEEL,MATERIAL=IRON,FORM=MITC4+", "0.4",
              "*SOLID SECTION,ELSET=SOLID,MATERIAL=PLY", "*ELSET,ELSET=SHELLS", "E,SINGLE,STEEL"]
    ex, ey, gxy, kx = 1e-3, -4e-4, 6e-4, 2e-3
    bend = 3e-3  # in-plane bending of the S4: exx varies with y
    fixed = ["*BOUNDARY"]
    for n, (x, y, _) in enumerate(points):
        u = [ex * x + gxy / 2 * y, gxy / 2 * x + ey * y, -kx * x * x / 2, 0.0, kx * x, 0.0]
        if x > 4:
            u[0] += bend * (x - 4) * (y - 0.5)
        fixed += [f"{n + 1},{q + 1},{q + 1},{v:.14g}" for q, v in enumerate(u)]
    fixed += [f"{n},{q},{q},{0.001 * (cube[n - 15][0] - 10) if q == 1 else 0}" for n in range(15, 23) for q in (1, 2, 3)]
    steps = ["*STEP", "*STATIC"] + fixed + ["*EL VTU,ELSET=SHELLS", "S,E", "*EL VTU,ELSET=STEEL", "S", "*NODE FILE", "U",
                                             "*EL FILE", "S,E,SNEG", "*END STEP"]
    solve(exe, folder, "values", lines + steps)
    data, names = read_vtu(folder / "values_SHELLS.1.vtu")
    part, _ = read_vtu(folder / "values_STEEL.1.vtu")
    series = (folder / "values_SHELLS.pvd").read_text()
    connectivity = [n for e in elements[:2 * half] for n in e] + [5, 6, 13, 12, 6, 7, 14, 13]
    check(list(data["NODE"][1]) == connectivity and data["ELEMENT"][1] == tuple(range(1, first + 2))
          and data["NPLIES"][1] == (3,) * half + (1,) * (half + 2)
          and data["types"][1] == (5 if kind == "S3" else 9,) * 2 * half + (9, 9)
          and data["connectivity"][1] == tuple(range(2 * half * corners + 8)) and part["ELEMENT"][1] == (first, first + 1)
          and set(part) & {"S_BOT", "E_BOT", "S_PLY001"} == {"S_BOT"} and series.count("<DataSet") == 1
          and 'file="values_SHELLS.1.vtu"' in series and names["S_BOT"] == "XX YY ZZ XY YZ XZ"
          and names["S_PLY002"].startswith("S11_BOT S22_BOT S12_BOT S13_BOT S23_BOT S11_TOP"),
          f"{kind} *EL VTU: elements with their own nodes, arrays, element set and time series")

    def rows(name: str) -> list[tuple]:
        parts, values = data[name]
        return [values[k:k + parts] for k in range(0, len(values), parts)]

    def ply(angle: float, z: float) -> tuple[Vector, Vector]:
        co, si, x = math.cos(math.radians(angle)), math.sin(math.radians(angle)), ex + z * kx
        a, b = x * co * co + ey * si * si + gxy * si * co, x * si * si + ey * co * co - gxy * si * co
        g = 2 * (ey - x) * si * co + gxy * (co * co - si * si)
        return [a, b, g / 2], [(e1 * a + nu12 * e2 * b) / d, (e2 * b + nu12 * e2 * a) / d, g12 * g]

    error = 0.0
    n = half * corners
    composite, single, steel = range(n), range(n, 2 * n), range(2 * n, 2 * n + 8)
    layup = [(composite, 1, 45.0, -0.2, -0.1), (composite, 2, 0.0, -0.1, 0.1), (composite, 3, -30.0, 0.1, 0.2),
             (single, 1, 90.0, -0.2, 0.2)]
    for group, layer, angle, z0, z1 in layup:
        strain = ply(angle, z0)[0] + ply(angle, z1)[0]
        stress = ply(angle, z0)[1] + ply(angle, z1)[1]
        for n in group:
            values = rows(f"S_PLY{layer:03d}")[n]
            error = max(error, max(abs(v - w) for v, w in zip(values[:3] + values[5:8], stress)) / 150)
            error = max(error, max(abs(v - w) for v, w in zip(rows(f"E_PLY{layer:03d}")[n], strain)) / 1e-3)
    check(error < 1e-5, f"{kind} *EL VTU: exact ply values at the corners, not averaged between layups: error {error:.1e}")
    empty = all(math.isnan(v) for name, group in (("S_PLY001", steel), ("S_PLY002", single), ("S_BOT", composite),
                                                  ("S_TOP_MISES", single)) for n in group for v in rows(name)[n])
    check(empty and not any(math.isnan(v) for n in steel for v in rows("S_TOP")[n] + rows("E_BOT")[n]),
          f"{kind} *EL VTU: no value (NaN) where an element does not have the result")
    error = 0.0
    for n in steel:
        x, y, _ = points[connectivity[n] - 1]
        for z, side in ((-0.2, "BOT"), (0.2, "TOP")):
            a = ex + z * kx + bend * (y - 0.5)
            sx, sy = 210000 / 0.91 * (a + 0.3 * ey), 210000 / 0.91 * (ey + 0.3 * a)
            values = rows(f"S_{side}")[n]
            error = max(error, abs(values[0] - sx) / 200, abs(values[1] - sy) / 200)
            t = values
            mises = math.sqrt(t[0]**2 + t[1]**2 - t[0] * t[1] + 3 * (t[3]**2 + t[4]**2 + t[5]**2))
            error = max(error, abs(rows(f"S_{side}_MISES")[n][0] - mises) / 200)
    check(error < 1e-5, f"{kind} *EL VTU: isotropic S4 stresses varying within the element, exact at the corners: error {error:.1e}")
    frd = (folder / "values.frd").read_text()
    block = frd[frd.index(" -4  STRESS"):].split("\n -3")[0]
    nodes = {int(line[3:13]) for line in block.splitlines() if line.startswith(" -1")}
    check("_PLY" not in frd and not nodes & {1, 2, 8, 9} and nodes >= {4, 5, 6, 7} | set(range(15, 23)),
          f"{kind} .frd file: no stresses at the nodes of the composite shell, others kept")

    supported = ["*BOUNDARY", "1,1,6", "8,1,6"] + [f"{n},1,3" for n in range(15, 23)]
    more = supported + ["*STEP,NLGEOM,INC=50", "*STATIC,DIRECT", "0.25,1.", "*CLOAD", "7,3,.01",
                        "*EL VTU,ELSET=SHELLS,FREQUENCY=2", "S", "*END STEP", "*STEP", "*FREQUENCY", "3", "*END STEP"]
    density = [line for text in lines for line in ([text, "*DENSITY", "7.8E-9"] if text == "210000.,0.3" else [text])]
    solve(exe, folder, "series", density + more)
    times = [float(v) for v in re.findall(r'timestep="([^"]+)"', (folder / "series_SHELLS.pvd").read_text())]
    frames = [read_vtu(folder / f"series_SHELLS.{k + 1}.vtu")[0] for k in range(len(times))]
    check(times[:2] == [0.5, 1.0] and len(times) == 5 and times[2] < times[3] < times[4]
          and max(abs(v) for v in frames[1]["U"][1]) > max(abs(v) for v in frames[0]["U"][1]),
          f"{kind} *EL VTU: increments of an NLGEOM step and modes of the next step in one time series")
    ok, _, log = run(exe, folder, "noset", lines + ["*STEP", "*STATIC", "*EL VTU,ELSET=NONE", "S", "*END STEP"])
    check(not ok and "has not yet been defined" in log, f"{kind} *EL VTU: unknown element set is an error")


def checks(exe: Path, folder: Path, kind: str) -> None:
    one = [(0.5, "PLY", 45.0)]
    three = [(0.1, "PLY", 45.0), (0.25, "PLY", 45.0), (0.15, "PLY", 45.0)]
    for step in ("LINEAR", "NLGEOM", "FREQUENCY"):
        a, b = (strip(exe, folder, kind, layers, step, 0.5) for layers in (three, one))
        error = max(abs(p / q - 1) for p, q in zip(a, b) if abs(q) > 1e-6)
        check(error < 1e-5, f"{kind} {step}: one ply split into three layers, difference {error:.1e}")
    plate(exe, folder, kind, "0-90", [(0.4, "PLY", 0.0), (0.4, "PLY", 90.0)], False)
    plate(exe, folder, kind, "90-0-0", [(0.4, "PLY", 90.0), (0.2, "PLY", 0.0), (0.4, "PLY", 0.0)], False)
    plate(exe, folder, kind, "0-90-0", [(0.05, "PLY", 0.0), (0.1, "PLY", 90.0), (0.05, "PLY", 0.0)], True)
    sandwich(exe, folder, kind)
    layup = [(0.15, "PLY", 45.0), (0.2, "HEAVY", 0.0), (0.15, "PLY", -30.0)]
    for step in ("LINEAR", "NLGEOM"):
        compare(f"{kind} {step} [45/0/-30] strip against S8R", strip(exe, folder, kind, layup, step),
                strip(exe, folder, "S8R", layup, step), 0.02)
    a, b = (strip(exe, folder, shell, layup, "FREQUENCY") for shell in (kind, "S8R"))
    error = max(abs(p / q - 1) for p, q in zip(a, b))
    check(error < 0.02, f"{kind} [45/0/-30] strip, four frequencies against S8R: difference {error:.1e}")

    unequal = [(0.6, "HEAVY", 0.0), (0.4, "PLY", 45.0)]
    for step in ("LINEAR", "NLGEOM"):
        a, b = (strip(exe, folder, shell, unequal, step, 0.5, 2e6) for shell in (kind, "S8R"))
        error = max(abs(p / q - 1) for p, q in zip(a[:2], b[:2]))
        check(error < 0.01, f"{kind} {step} rotating strip with OFFSET against S8R, deflection {b[0]:.3g}: "
                            f"difference {error:.1e}")
        if step == "NLGEOM":
            modes = max(abs(p / q - 1) for p, q in zip(a[2:], b[2:]))
            check(len(a) == 6 and modes < 0.015, f"{kind} rotating bent strip, four frequencies against S8R: "
                                                 f"difference {modes:.1e}")

    preloaded_modes(exe, folder, kind)
    preloaded_buckling(exe, folder, kind)
    layer_stress(exe, folder, kind)
    turned_layers(exe, folder, kind)
    interlaminar_shear(exe, folder, kind)
    element_values(exe, folder, kind)

    points, elements = grid(kind, 4, 2, 4.0, 2.0)
    load = ["*BOUNDARY", "1,1,6", "6,1,6", "11,1,6", "*STEP", "*STATIC", "*CLOAD", "5,3,1.",
            "*NODE PRINT,NSET=N", "U", "*END STEP"]
    tips = []
    for second in ("R90", ""):
        lines = deck(kind, points, elements, [(0.1, "PLY", 0.0)])
        lines[-2] += ",ORIENTATION=R90"
        dat = solve(exe, folder, "default_axis", lines + [f"0.1,,PLY,{second}"] + load)
        tips.append(table(dat, "displacements")[5][2])
    check(tips[0] == tips[1], f"{kind} layer without orientation uses that of the section")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-laminate-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            checks(exe, folder, kind)
        three = [(0.1, "PLY", 45.0), (0.25, "PLY", 45.0), (0.15, "PLY", 45.0)]
        for kind, form in (("S3", "MITC4+"), ("S4", "MITC3+")):
            lines = [line.replace(FORM[kind], ",FORM=" + form) for line in deck(kind, *grid(kind, 2, 2, 1.0, 1.0), three)]
            ok, _, log = run(exe, folder, "wrong", lines + ["*STEP", "*STATIC", "*END STEP"])
            check(not ok and "COMPOSITE" in log or not ok and "requires ordinary" in log, f"{kind} COMPOSITE with FORM={form} is rejected")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
