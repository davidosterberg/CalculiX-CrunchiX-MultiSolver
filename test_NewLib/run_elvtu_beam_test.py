#!/usr/bin/env python3
"""Check S/SBEAM semantics and mixed beam output from native *EL VTU."""

import argparse
import math
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path


def fail(message):
    raise SystemExit(f"FAILED: {message}")


def get_array(root, name):
    array = root.find(f'.//PointData/DataArray[@Name="{name}"]')
    return None if array is None else [float(x) for x in array.text.split()]


def run_case(executable, work, deck, label, expect_solid_stress):
    work.mkdir(parents=True, exist_ok=True)
    (work / "beam.inp").write_text(deck.replace("ELVTU_LABEL", label))
    run = subprocess.run([executable, "beam"], cwd=work, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         timeout=120)
    if run.returncode != 0 or "Job finished" not in run.stdout:
        fail(f"solver failed in {work}:\n{run.stdout[-3000:]}")

    dat = (work / "beam.dat").read_text(errors="replace")
    if "recovered beam stresses" not in dat:
        fail("*EL PRINT, SBEAM did not print a recovered-stress header")
    sbeam_center = None
    for line in dat.splitlines():
        fields = line.split()
        # elem, station, point, y, z, s11 ... s23, smises
        if len(fields) == 12 and fields[:3] == ["2", "1", "0"]:
            sbeam_center = float(fields[5])
            break
    if sbeam_center is None:
        fail("*EL PRINT, SBEAM did not print centerline stress samples")

    beam_path = work / "beam_elements_beams.1.vtu"
    beam_pvd = work / "beam_elements_beams.pvd"
    beam_root = ET.parse(beam_path).getroot()
    beam_piece = beam_root.find(".//Piece")
    if beam_piece is None or beam_piece.attrib != {
            "NumberOfPoints": "744", "NumberOfCells": "457"}:
        fail(f"unexpected beam mesh counts: {None if beam_piece is None else beam_piece.attrib}")
    types = [int(x) for x in beam_root.find(
        './/Cells/DataArray[@Name="types"]').text.split()]
    offsets = [int(x) for x in beam_root.find(
        './/Cells/DataArray[@Name="offsets"]').text.split()]
    connectivity = beam_root.find(
        './/Cells/DataArray[@Name="connectivity"]').text.split()
    if types.count(13) != 456 or types.count(21) != 1:
        fail("expected 456 wedge cells and one quadratic line")
    if offsets[-1] != len(connectivity):
        fail("cell offsets do not end at the connectivity length")
    stress = get_array(beam_root, "S")
    mises = get_array(beam_root, "S_MISES")
    if stress is None or len(stress) != 744 * 6 or math.isnan(stress[18]):
        fail("SBEAM did not create circular beam stress including centerline samples")
    if sum(math.isnan(x) for x in stress) != 18:
        fail("unsupported line must have no tensor stress")
    if mises is None or len(mises) != 744 or sum(math.isnan(x) for x in mises) != 3:
        fail("unsupported line must have no von Mises stress")
    if label == "S" and abs(stress[18] - sbeam_center) > 1.e-1:
        fail("VTU S centerline stress does not match SBEAM recovery")
    datasets = ET.parse(beam_pvd).findall(".//DataSet")
    if len(datasets) != 1 or not (work / datasets[0].attrib["file"]).is_file():
        fail("beam PVD does not reference its generated VTU")

    solid_header = (work / "beam_elements.1.vtu").read_bytes().split(
        b"<AppendedData", 1)[0].decode("utf-8")
    point_data = solid_header.split("<PointData", 1)[1].split(
        "</PointData>", 1)[0]
    has_solid_stress = 'Name="S"' in point_data
    if has_solid_stress != expect_solid_stress:
        fail(f"*EL VTU {label} solid-stress activation is incorrect")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ccx", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--work", required=True)
    args = parser.parse_args()

    source = Path(args.input).read_text()
    element_start = source.index("*ELEMENT, TYPE=B32, ELSET=Eall")
    source = (source[:element_start] +
              "100, 0., 0.1, 0.\n101, 0., 0., 0.1\n"
              "102, 0.1, 0., 0.\n103, 0., 0., 0.\n" +
              source[element_start:])
    element_start = source.index("*ELEMENT, TYPE=B32, ELSET=Eall")
    element_end = source.index("*BOUNDARY", element_start)
    section_start = source.index("*BEAM SECTION,ELSET=Eall", element_end)
    step_start = source.index("*STEP", section_start)
    element_lines = source[element_start:element_end].splitlines()
    mixed_elements = ["*ELEMENT, TYPE=B32, ELSET=Ecirc"]
    mixed_elements.extend(line for line in element_lines[1:]
                          if not line.lstrip().startswith("1,"))
    mixed_elements.extend(["*ELEMENT, TYPE=B32, ELSET=Erect", "1, 1, 3, 2",
                           "*ELEMENT, TYPE=C3D4, ELSET=Solid",
                           "21, 103, 102, 100, 101"])
    sections = ("*BEAM SECTION,ELSET=Ecirc,MATERIAL=EL,SECTION=CIRC\n"
                "0.01\n0.d0,1.d0,0.d0\n"
                "*BEAM SECTION,ELSET=Erect,MATERIAL=EL,SECTION=RECT\n"
                "0.02,0.03\n0.d0,1.d0,0.d0\n"
                "*SOLID SECTION,ELSET=Solid,MATERIAL=EL\n")
    boundary_and_material = source[element_end:section_start]
    boundary_and_material = boundary_and_material.replace(
        "*MATERIAL", "100,1,3\n101,1,3\n102,1,3\n103,1,3\n*MATERIAL")
    deck = (source[:element_start] + "\n".join(mixed_elements) + "\n" +
            boundary_and_material + sections + source[step_start:])
    deck = deck.replace("*STEP,NLGEOM", "*STEP")
    deck = deck.replace("*EL PRINT,ELSET=EALL\nS",
                        "*EL PRINT,ELSET=Ecirc\nSBEAM\n*EL VTU\nELVTU_LABEL")

    work = Path(args.work)
    run_case(args.ccx, work / "beam_only", deck, "SBEAM", False)
    run_case(args.ccx, work / "all_stress", deck, "S", True)
    print("mixed beam *EL VTU S/SBEAM test passed")


if __name__ == "__main__":
    main()
