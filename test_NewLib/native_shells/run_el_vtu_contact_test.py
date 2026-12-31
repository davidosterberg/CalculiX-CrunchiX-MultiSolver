#!/usr/bin/env python3
"""Check the contact results CSTR and CDIS of *EL VTU.

A small block is pressed onto a larger one, whose top is the slave surface, so
that a part of the slave nodes is not in contact.

* In every frame CPRESS, CSHEAR1/2, COPEN and CSLIP1/2 (and the magnitude CSLIP of
  the latter) are those of the CONTACT block of the .frd file, for face-to-face
  (hard, tied, C3D8 and C3D10), node-to-face and mortar contact.
* CPRESS is NaN away from the slave surface, and zero at slave nodes without
  contact, where the opening is NaN.
* Uniform pressure equals the normal stress; compression is positive.
* Eigenmodes, a contact pair that is removed, element sets without slave
  nodes and models without contact.
* A deck without CSTR and CDIS has the same files as before: no new array and,
  with --reference <older executable>, the same bytes.
"""

from __future__ import annotations

import argparse
import math
import tempfile
from pathlib import Path

from run_el_vtu_solid_test import EDGES, TETS, element_lines
from run_native_lamina_test import check, run
from run_native_laminate_test import read_vtu

FACE = {"C3D8": ("S1", "S2")}  # bottom and top of the brick
STRESSES = {"CPRESS": 3, "CSHEAR1": 4, "CSHEAR2": 5}
RELATIVE = {"COPEN": 0, "CSLIP1": 1, "CSLIP2": 2, "CSLIP": 6}
CONTACT = {**STRESSES, **RELATIVE}
BASIC = ["U", "NODE", "THICKNESS", "S", "S_MISES", "S_AVG", "S_AVG_MISES", "ELEMENT", "NPLIES", "points",
         "connectivity", "offsets", "types"]

HARD = ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.E7,1.", "*FRICTION", "0.3,1.E5"]
TIED = ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED", "1.E6,1.E5"]
F2F, N2F, MORTAR = "SURFACE TO SURFACE", "NODE TO SURFACE", "MORTAR"


class Block:
    """Regular mesh with the nodes and faces of its bottom and top."""

    def __init__(self, kind: str, name: str, low: tuple[float, ...], high: tuple[float, ...],
                 count: tuple[int, int, int], first_node: int, first_element: int) -> None:
        self.first_node, self.points = first_node, []
        self.kind, self.name, self.first_element = kind, name, first_element
        nx, ny, nz = count
        for k in range(nz + 1):
            for j in range(ny + 1):
                for i in range(nx + 1):
                    self.points.append([a + (b - a) * s for a, b, s in zip(low, high, (i / nx, j / ny, k / nz))])

        def node(i: int, j: int, k: int) -> int:
            return i + (nx + 1) * (j + (ny + 1) * k)

        elements = [tuple(node(i + a, j + b, k + c) for c in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)))
                    for k in range(nz) for j in range(ny) for i in range(nx)]
        if kind == "C3D10":
            middle: dict[tuple[int, int], int] = {}
            tets = []
            for h in elements:
                for t in TETS:
                    e = [h[v] for v in t]
                    for a, b in EDGES[4]:
                        key = (min(e[a], e[b]), max(e[a], e[b]))
                        if key not in middle:
                            middle[key] = len(self.points)
                            self.points.append([(p + q) / 2 for p, q in zip(self.points[key[0]], self.points[key[1]])])
                        e.append(middle[key])
                    tets.append(tuple(e))
            elements = tets
        self.elements = [tuple(first_node + v for v in e) for e in elements]
        self.level = low[2], high[2]

    def nodes(self, top: bool) -> list[int]:
        return [self.first_node + i for i, p in enumerate(self.points) if abs(p[2] - self.level[top]) < 1e-9]

    def lines(self) -> list[str]:
        text = [f"*NODE,NSET=N{self.name}"]
        text += [f"{self.first_node + i}," + ",".join(f"{v:.12g}" for v in p) for i, p in enumerate(self.points)]
        for top, name in ((False, "BOT"), (True, "TOP")):
            text += [f"*NSET,NSET={self.name}{name}"] + [f"{n}," for n in self.nodes(top)]
        return text + element_lines(self.kind, self.name, self.elements, self.first_element)

    def surface(self, name: str, top: bool) -> list[str]:
        text, nodes = [f"*SURFACE,NAME={name}"], set(self.nodes(top))
        for i, e in enumerate(self.elements):
            if self.kind == "C3D8":
                if set(e[4:] if top else e[:4]) <= nodes:
                    text.append(f"{self.first_element + i},{FACE['C3D8'][top]}")
            else:
                for f, corners in enumerate(((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2))):
                    if {e[c] for c in corners} <= nodes:
                        text.append(f"{self.first_element + i},S{f + 1}")
        return text


def model(kind: str, interaction: list[str] | None, contact: str = F2F, wide: bool = True) -> tuple[list[str], Block]:
    """The lower block LOW (slave, two units longer if wide) and the upper block UPP (master)."""
    length, nx = (3.0, 6) if wide else (1.0, 2)
    low = Block(kind, "LOW", (0, 0, 0), (length, 1, 1), (nx, 2, 2), 1, 1)
    upper = Block(kind, "UPP", (0, 0, 1), (1, 1, 2), (1, 1, 1), len(low.points) + 1, len(low.elements) + 1)
    lines = low.lines() + upper.lines() + ["*ELSET,ELSET=ALL", "LOW,UPP"]
    lines += ["*MATERIAL,NAME=M", "*ELASTIC", "210000.,0.3", "*DENSITY", "7.8E-9", "*SOLID SECTION,ELSET=ALL,MATERIAL=M"]
    if interaction:
        lines += low.surface("SLAVE", True) + upper.surface("MASTER", False)
        lines += ["*SURFACE INTERACTION,NAME=SI"] + interaction
        lines += [f"*CONTACT PAIR,INTERACTION=SI,TYPE={contact}", "SLAVE,MASTER"]
    return lines, low


def step(output: list[str], push: float = -0.001, shear: float = 0.0002, nlgeom: bool = True) -> list[str]:
    return ["*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC,DIRECT", "0.5,1.", "*BOUNDARY", "LOWBOT,1,3",
            f"UPPTOP,1,1,{shear}", "UPPTOP,2,2", f"UPPTOP,3,3,{push}"] + output + ["*END STEP"]


FRD = ["*NODE FILE", "U", "*EL FILE", "S", "*CONTACT FILE", "CDIS,CSTR"]


def calculate(exe: Path, folder: Path, job: str, lines: list[str]) -> str:
    ok, _, log = run(exe, folder, job, lines)
    if not ok:
        raise AssertionError(f"{job} failed: {log[-1500:]}")
    return log


def frd_contact(path: Path) -> list[dict[int, list[float]]]:
    """The CONTACT blocks of an ascii .frd file, one for every frame, with the magnitude of the slip."""
    blocks: list[dict[int, list[float]]] = []
    active = False
    for line in path.read_text().splitlines():
        if line.startswith(" -4"):
            active = line.split()[1] == "CONTACT"
            if active:
                blocks.append({})
        elif line.startswith(" -5") and active:
            continue
        elif line.startswith(" -1") and active:
            row = [float(line[k:k + 12]) for k in range(13, 85, 12)]
            blocks[-1][int(line[3:13])] = row + [math.hypot(row[1], row[2])]
        elif line.startswith(" -3"):
            active = False
    return blocks


def frames(folder: Path, base: str) -> list[Path]:
    """The files of the .pvd collection."""
    text = (folder / f"{base}.pvd").read_text()
    return [folder / part.split('"')[0] for part in text.split('file="')[1:]]


def compare(folder: Path, job: str, slave: set[int], count: int) -> tuple[float, int, int]:
    """Largest pressure, points of slave nodes with and without contact in the last frame."""
    files, blocks = frames(folder, f"{job}_elements"), frd_contact(folder / f"{job}.frd")
    check(len(files) == len(blocks) == count, f"{job}: {count} frames with contact results in both files")
    closed = open_ = 0
    data: dict = {}
    for path, block in zip(files, blocks):
        data, _ = read_vtu(path)
        nodes = data["NODE"][1]
        missing = {n for n, v in zip(nodes, data["COPEN"][1]) if math.isnan(v)} & slave
        closed = sum(n in slave and n not in missing for n in nodes)
        open_ = sum(n in missing for n in nodes)
        for name, column in CONTACT.items():
            parts, values = data[name]
            assert parts == 1 and len(values) == len(nodes), name
            size = max([abs(r[column]) for r in block.values()] + [1e-30])
            for node, value in zip(nodes, values):
                expected = block.get(node, [0.0] * 7)[column]
                if node not in slave:
                    good = math.isnan(value) and expected == 0.0
                elif node in missing:
                    good = expected == 0.0 and (value == 0.0 if name in STRESSES else math.isnan(value))
                else:
                    good = node in block and abs(value - expected) <= 2e-5 * size
                if not good:
                    raise AssertionError(f"{path.name}: {name} at node {node} is {value}, .frd {block.get(node)}")
    return max(abs(v) for v in data["CPRESS"][1] if not math.isnan(v)), closed, open_


def against_frd(exe: Path, folder: Path) -> None:
    cases = (("hard", "C3D8", HARD, F2F), ("quadratic", "C3D10", HARD, F2F), ("tied", "C3D8", TIED, F2F),
             ("nodal", "C3D8", HARD, N2F), ("mortar", "C3D8", HARD, MORTAR))
    for job, kind, interaction, contact in cases:
        lines, low = model(kind, interaction, contact)
        output = FRD + ["*EL VTU", "S,CSTR,CDIS"]
        calculate(exe, folder, job, lines + step(output) + step(output, -0.002))
        pressure, closed, open_ = compare(folder, job, set(low.nodes(True)), 4)
        data, _ = read_vtu(frames(folder, f"{job}_elements")[-1])
        shear = max(abs(v) for v in data["CSHEAR1"][1] if not math.isnan(v))
        slip = max(v for v in data["CSLIP"][1] if not math.isnan(v))
        check(pressure > 1.0 and shear > 0.1 and slip > 1e-6 and closed > 0 and (open_ > 0) == (contact != MORTAR)
              and set(BASIC + list(CONTACT)) == set(data),
              f"{job}: {kind}, {contact.lower()}: contact arrays are those of the .frd file, pressure up to "
              f"{pressure:.0f}, {closed} points of slave nodes in contact, {open_} without")

        # without *CONTACT FILE, and with one of the labels only
        single = job + "_only"
        for label, names in (("CSTR", STRESSES), ("CDIS", RELATIVE)):
            calculate(exe, folder, single, lines + step(["*EL VTU", label]) + step([], -0.002))
            other = [read_vtu(p)[0] for p in frames(folder, f"{single}_elements")]
            full = [read_vtu(p)[0] for p in frames(folder, f"{job}_elements")]
            same = len(other) == 4 and all(
                a == b or (math.isnan(a) and math.isnan(b)) or abs(a - b) <= 1e-9 * (1 + abs(b))
                for o, f in zip(other, full) for n in names for a, b in zip(o[n][1], f[n][1]))
            check(same and all(set(CONTACT) & set(o) == set(names) and "S" not in o for o in other),
                  f"{job}: {label} alone, no *CONTACT FILE: {', '.join(names)}, held in the next step")


def uniform(exe: Path, folder: Path) -> None:
    for contact in (F2F, N2F):
        lines, low = model("C3D8", HARD[:2], contact, wide=False)
        lines[lines.index("210000.,0.3")] = "210000.,0."
        calculate(exe, folder, "uniform", lines + step(["*EL VTU", "S,CSTR"], shear=0.0, nlgeom=False))
        data, _ = read_vtu(frames(folder, "uniform_elements")[-1])
        top = set(low.nodes(True))
        found = [(p, -data["S"][1][6 * k + 2]) for k, (n, p) in enumerate(zip(data["NODE"][1], data["CPRESS"][1]))
                 if n in top]
        # both blocks in series with the contact stiffness of 1e7
        exact = 0.001 / (2 / 210000.0 + 1e-7)
        check(all(abs(v / exact - 1) < 1e-3 for pair in found for v in pair),
              f"{contact.lower()}: uniform pressure {found[0][0]:.4f}, minus the normal stress {found[0][1]:.4f}, "
              f"exact {exact:.4f}")


def special(exe: Path, folder: Path) -> None:
    output = FRD + ["*EL VTU", "S,CSTR,CDIS"]

    # eigenmodes of the preloaded model
    modes = ["*STEP,PERTURBATION", "*FREQUENCY", "2", "*BOUNDARY", "UPPTOP,1,3"] + output + ["*END STEP"]
    lines, low = model("C3D8", HARD)
    calculate(exe, folder, "modes", lines + step(output) + modes)
    compare(folder, "modes", set(low.nodes(True)), 4)
    lines, low = model("C3D8", HARD, N2F)
    calculate(exe, folder, "nmodes", lines + step(output) + modes)
    data = [read_vtu(p)[0] for p in frames(folder, "nmodes_elements")]
    check(len(data) == 4 and all(math.isnan(v) for d in data[2:] for n in CONTACT for v in d[n][1]),
          "nmodes: NaN in the eigenmodes with node-to-face contact, which the .frd file does not have")

    # removed contact pair: the arrays remain
    lines, low = model("C3D8", HARD)
    second = step([])
    second[3:3] = ["*MODEL CHANGE,TYPE=CONTACT PAIR,REMOVE", "SLAVE,MASTER"]
    calculate(exe, folder, "removed", lines + step(output) + second)
    data = [read_vtu(p)[0] for p in frames(folder, "removed_elements")]
    last = data[-1]
    check(len(data) == 4 and all(set(CONTACT) <= set(d) for d in data)
          and all(math.isnan(v) or v == 0.0 for n in STRESSES for v in last[n][1])
          and all(math.isnan(v) for n in RELATIVE for v in last[n][1]),
          "removed: no pressure after *MODEL CHANGE,REMOVE")

    # element sets, and the arrays S are the same with and without contact arrays
    log = calculate(exe, folder, "sets", lines + step(["*EL VTU,ELSET=UPP", "S,CSTR", "*EL VTU,ELSET=LOW", "S,CSTR"]))
    master, slave = (read_vtu(frames(folder, f"sets_{name}")[-1])[0] for name in ("UPP", "LOW"))
    check(all(math.isnan(v) for v in master["CPRESS"][1]) and max(v for v in slave["CPRESS"][1] if v == v) > 1.0
          and log.count("*INFO in elvtu: no contact results") == 1,
          "sets: values for the slave side, NaN and one message for the master side")

    # no contact
    lines, _ = model("C3D8", None)
    log = calculate(exe, folder, "none", lines + step(["*EL VTU", "S,CSTR,CDIS"]))
    data, _ = read_vtu(frames(folder, "none_elements")[-1])
    check(set(data) == set(BASIC) and "no contact arrays for" in log,
          "none: warning and no contact arrays in a model without contact")


def unchanged(exe: Path, folder: Path, reference: Path | None) -> None:
    lines, _ = model("C3D8", HARD)
    calculate(exe, folder, "plain", lines + step(FRD + ["*EL VTU", "S"]))
    calculate(exe, folder, "more", lines + step(FRD + ["*EL VTU", "S,CSTR,CDIS"]))
    for a, b in zip(frames(folder, "plain_elements"), frames(folder, "more_elements")):
        plain, more = read_vtu(a)[0], read_vtu(b)[0]
        same = all(p == q or (math.isnan(p) and math.isnan(q)) or abs(p - q) <= 1e-9 * (1 + abs(q))
                   for n in BASIC for p, q in zip(plain[n][1], more[n][1]))
        check(list(plain) == BASIC and same and list(more) == BASIC[:7] + list(CONTACT) + BASIC[7:],
              f"{a.name}: only S requested, no contact arrays, the other arrays as with them")
    if reference:
        old = folder / "old"
        old.mkdir()
        calculate(reference, old, "plain", lines + step(FRD + ["*EL VTU", "S"]))
        new = sorted(folder.glob("plain_elements.*"))
        check(len(new) == 3 and all(p.read_bytes() == (old / p.name).read_bytes() for p in new),
              f"plain: {len(new)} files with the same bytes as those of {reference.name}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="executable without CSTR and CDIS for a comparison of files")
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="ccx_vtu_contact_") as temporary:
        folder = args.keep or Path(temporary)
        folder.mkdir(parents=True, exist_ok=True)
        exe = args.ccx.resolve()
        uniform(exe, folder)
        against_frd(exe, folder)
        special(exe, folder)
        unchanged(exe, folder, args.reference.resolve() if args.reference else None)


if __name__ == "__main__":
    main()
