#!/usr/bin/env python3
"""Check the cell data part_id of *EL VTU (label PART).

* The number of the *ELEMENT card in the order of the deck, also for cards in an
  *INCLUDE file, without ELSET and with an ELSET that was used before.
* *ELSET cards have no influence; part_names lists the ELSET of every card.
* Files of an element set keep the numbers; beam files have them.
* Without the label nothing is written, and the other data are the same.
* After a restart the parts are not known: 0.
"""

from __future__ import annotations

import argparse
import re
import tempfile
from pathlib import Path

from run_native_lamina_test import check, run
from run_native_laminate_test import read_vtu


def cube(first: int, x: float) -> list[str]:
    points = [(x + a, b, c) for c in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
    return [f"{first + i},{p[0]},{p[1]},{p[2]}" for i, p in enumerate(points)]


def brick(element: int, first: int) -> str:
    return ",".join(str(v) for v in (element, *range(first, first + 8)))


NAMES = ["PLATE", "BOLT", "", "PLATE", "SHELL", "BEAM"]
PARTS = {40: 1, 7: 2, 12: 3, 13: 3, 2: 4, 90: 5, 91: 6}

MODEL = (["*NODE,NSET=ALL"] + [line for k in range(5) for line in cube(1 + 8 * k, 2.0 * k)]
         + ["51,20.,0.,0.", "52,21.,0.,0.", "53,21.,1.,0.", "54,20.,1.,0.", "61,30.,0.,0.", "62,31.,0.,0.", "63,32.,0.,0."]
         + ["*ELEMENT,TYPE=C3D8,ELSET=PLATE", brick(40, 1), "*INCLUDE,INPUT=bolt.inc",
            "*ELEMENT,TYPE=C3D8", brick(12, 17), brick(13, 25),
            "*ELSET,ELSET=MIXED", "40,12", "*ELSET,ELSET=BOLT", "40",
            "*ELEMENT,TYPE=C3D8R,ELSET=PLATE", brick(2, 33),
            "*ELEMENT,TYPE=S4R,ELSET=SHELL", "90,51,52,53,54", "*ELEMENT,TYPE=B32,ELSET=BEAM", "91,61,62,63",
            "*ELSET,ELSET=SOLIDS", "PLATE,BOLT,12,13", "*MATERIAL,NAME=M", "*ELASTIC", "210000.,0.3",
            "*SOLID SECTION,ELSET=SOLIDS,MATERIAL=M", "*SHELL SECTION,ELSET=SHELL,MATERIAL=M", "0.1",
            "*BEAM SECTION,ELSET=BEAM,MATERIAL=M,SECTION=CIRC", "0.1", "0.,0.,1.",
            "*BOUNDARY", "ALL,1,3"])


def step(output: list[str]) -> list[str]:
    return ["*STEP", "*STATIC"] + output + ["*END STEP"]


def names(path: Path) -> list[str] | None:
    text = path.read_bytes().split(b"<AppendedData")[0].decode()
    found = re.search(r'Name="part_names" NumberOfTuples="(\d+)"[^>]*>([^<]*)<', text)
    if not found:
        return None
    # One string per part, not one for all: ParaView shows single values in its tooltip
    entries = bytes(int(v) for v in found.group(2).split()).decode().split("\0")
    if entries.pop() != "" or len(entries) != int(found.group(1)):
        raise AssertionError((found.group(1), entries))
    if [e.split("=")[0] for e in entries] != [str(k + 1) for k in range(len(entries))]:
        raise AssertionError(entries)
    return [e.split("=")[1] for e in entries]


def cells(data: dict) -> dict[int, int]:
    return dict(zip(data["ELEMENT"][1], data["part_id"][1]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx_vtu_part_") as temporary:
        folder = Path(temporary)
        (folder / "bolt.inc").write_text("*ELEMENT,TYPE=C3D8,ELSET=BOLT\n" + brick(7, 9) + "\n")

        def calculate(job: str, lines: list[str]) -> None:
            ok, _, log = run(exe, folder, job, lines)
            if not ok:
                raise AssertionError(f"{job} failed: {log[-1500:]}")

        calculate("parts", MODEL
                  + step(["*EL VTU", "S,PART", "*EL VTU,ELSET=MIXED", "PART"]) + step([]))
        for frame in (1, 2):
            path = folder / f"parts_elements.{frame}.vtu"
            data, _ = read_vtu(path)
            check(cells(data) == {e: p for e, p in PARTS.items() if e != 91} and names(path) == NAMES
                  and data["part_id"][0] == 1, f"{path.name}: part_id {cells(data)}, names {names(path)}")
        path = folder / "parts_MIXED.1.vtu"
        check(cells(read_vtu(path)[0]) == {12: 3, 40: 1} and names(path) == NAMES, f"{path.name}: the same numbers")

        path = folder / "parts_elements_beams.1.vtu"
        text = path.read_text()
        values = re.search(r'Name="part_id" format="ascii">([^<]*)<', text)
        check(values is not None and set(values.group(1).split()) == {"6"} and names(path) == NAMES,
              f"{path.name}: part 6 in every cell")

        calculate("plain", MODEL + step(["*EL VTU", "S"]))
        plain, full = (read_vtu(folder / f"{job}_elements.1.vtu")[0] for job in ("plain", "parts"))
        same = all(repr(plain[n]) == repr(full[n]) for n in plain)
        check("part_id" not in plain and list(full) == [n for k in plain for n in ((k, "part_id") if k == "NPLIES" else (k,))]
              and same and names(folder / "plain_elements.1.vtu") is None
              and '"part' not in (folder / "plain_elements_beams.1.vtu").read_text(), "without PART: no part data")

        solid = ["*NODE,NSET=ALL"] + cube(1, 0.0) + ["*ELEMENT,TYPE=C3D8,ELSET=E", brick(1, 1), "*MATERIAL,NAME=M",
                 "*ELASTIC", "210000.,0.3", "*SOLID SECTION,ELSET=E,MATERIAL=M", "*BOUNDARY", "ALL,1,3"]
        calculate("first", solid + step(["*RESTART,WRITE"]))
        (folder / "again.rin").write_bytes((folder / "first.rout").read_bytes())
        calculate("again", ["*RESTART,READ"] + step(["*EL VTU", "PART"]))
        path = folder / "again_elements.1.vtu"
        check(set(read_vtu(path)[0]["part_id"][1]) == {0} and names(path) == [], "restart: part_id 0, no names")


if __name__ == "__main__":
    main()
