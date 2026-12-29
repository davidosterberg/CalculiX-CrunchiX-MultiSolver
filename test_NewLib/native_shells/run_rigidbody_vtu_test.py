#!/usr/bin/env python3
"""Check that *EL VTU includes rigid-body reference/dependent-node spiders."""

from __future__ import annotations

import argparse
import math
import tempfile
from pathlib import Path

from run_native_lamina_test import check, solve
from run_native_laminate_test import read_vtu


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()

    static_deck = [
        "*HEADING", "Rigid VTU spider regression",
        "*NODE,NSET=DEP",
        "1,0,0,0", "2,1,0,0", "3,1,1,0", "4,0,1,0",
        "5,0,0,1", "6,1,0,1", "7,1,1,1", "8,0,1,1",
        "*NODE", "9,0.5,0.5,0.5",
        "10,3,0,0", "11,4,0,0", "12,4,1,0", "13,3,1,0",
        "*ELEMENT,TYPE=C3D8,ELSET=E", "1,1,2,3,4,5,6,7,8",
        "*ELEMENT,TYPE=S4,ELSET=SKIN", "2,10,11,12,13",
        "*MATERIAL,NAME=M", "*ELASTIC", "1000.,0.3", "*DENSITY", "1.e-9",
        "*SOLID SECTION,ELSET=E,MATERIAL=M",
        "*MATERIAL,NAME=ORTHO", "*ELASTIC,TYPE=ENGINEERING CONSTANTS",
        "1000.,900.,800.,0.25,0.2,0.3,400.,350.", "300.",
        "*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON", "1500.,1200.,50.,200.,80.",
        "*SHELL SECTION,ELSET=SKIN,MATERIAL=ORTHO,FORM=MITC4+", "0.1",
        "*RIGID BODY,NSET=DEP,REFNODE=9",
        "*STEP,NLGEOM", "*STATIC", "1.,1.",
        "*BOUNDARY", "9,1,2", "9,3,3,0.1", "14,1,3",
        "10,1,6", "11,1,6", "12,1,6", "13,1,6",
        "*EL VTU", "S,E,UR,URMAX", "*END STEP",
    ]

    modal_deck = [
        "*HEADING", "Rigid VTU modal spider regression",
        "*NODE,NSET=DEP",
        "1,0,0,0", "2,1,0,0", "3,1,1,0", "4,0,1,0",
        "*NODE",
        "5,0,0,1", "6,1,0,1", "7,1,1,1", "8,0,1,1",
        "9,0,0,2", "10,1,0,2", "11,1,1,2", "12,0,1,2",
        "13,0.5,0.5,0",
        "*ELEMENT,TYPE=C3D8,ELSET=E",
        "1,1,2,3,4,5,6,7,8", "2,5,6,7,8,9,10,11,12",
        "*MATERIAL,NAME=M", "*ELASTIC", "1000.,0.3", "*DENSITY", "1.e-9",
        "*SOLID SECTION,ELSET=E,MATERIAL=M",
        "*RIGID BODY,NSET=DEP,REFNODE=13",
        "*STEP", "*FREQUENCY", "1",
        "*BOUNDARY", "13,1,2", "14,1,3",
        "9,1,3", "10,1,3", "11,1,3", "12,1,3",
        "*EL VTU", "S,E", "*END STEP",
    ]

    with tempfile.TemporaryDirectory(prefix="ccx-rigidbody-vtu-") as temp:
        folder = Path(temp)
        solve(exe, folder, "rigid", static_deck)
        data, _ = read_vtu(folder / "rigid_elements.1.vtu")
        solve(exe, folder, "modal", modal_deck)
        modal, _ = read_vtu(folder / "modal_elements.1.vtu")

    node_ids = data["NODE"][1]
    displacements = data["U"][1]
    components, stress = data["S"]
    line_ids = node_ids[8:]
    line_u = [displacements[i:i + 3] for i in range(36, len(displacements), 3)]
    line_stress = [stress[i:i + components] for i in range(12 * components, len(stress), components)]

    check(data["types"][1] == (12, 9) + (3,) * 8,
          "solid, shell and eight VTK line cells are written")
    check(data["offsets"][1] == (8, 12, 14, 16, 18, 20, 22, 24, 26, 28),
          "spider line connectivity follows the solid connectivity")
    check(line_ids == (10, 11, 12, 13) + tuple(n for dep in range(1, 9) for n in (9, dep)),
          "each rigid dependent node is connected to its reference node")
    check(len(line_u) == 16 and all(math.isclose(u[2], 0.1, abs_tol=1e-7) for u in line_u),
          "reference-node and dependent-node U values are present on spider points")
    check(all(math.isnan(v) for row in line_stress for v in row),
          "solid stress is NaN on spider-only points")
    check(data["ELEMENT"][1] == (1, 2) + (-1,) * 8
          and data["NPLIES"][1] == (0, 1) + (0,) * 8,
          "spider cells are marked as non-elements in cell metadata")
    ply_components, ply_stress = data["S_PLY001"]
    check(all(math.isnan(v) for v in ply_stress[12 * ply_components:]),
          "ply output arrays contain NaN at spider-only points")
    check(all(math.isnan(v) for v in data["URMAX"][1][2:])
          and all(v == 0 for v in data["URMAX_PLY"][1][2:])
          and all(math.isnan(v) for v in data["UR_PLY001"][1][4 * 2:]),
          "Puck cell arrays have empty spider values")

    modal_u = modal["U"][1]
    modal_spider_u = modal_u[16 * 3:]
    check(modal["types"][1] == (12, 12, 3, 3, 3, 3)
          and modal["NODE"][1][-8:] == (13, 1, 13, 2, 13, 3, 13, 4),
          "frequency output includes the rigid spider line cells")
    check(any(abs(v) > 1e-8 for v in modal_spider_u),
          "reference-node U is present for a rigid-body eigenmode")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
