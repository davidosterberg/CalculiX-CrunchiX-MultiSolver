#!/usr/bin/env python3
"""Check native S4 against analytical extension and shear patch solutions."""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASE = "mitc4p_native_s4_patch"
FLOAT = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?"


def field_values(
    frd: str, step: int, field: str, expected_nodes: set[int] | None = None
) -> dict[int, list[float]]:
    blocks = re.split(r"(?=^\s*1PSTEP\s)", frd, flags=re.MULTILINE)
    target_step = step + 1
    block = None
    for candidate in blocks:
        header = re.search(
            r"^\s*1PSTEP\s+\d+\s+\d+\s+(\d+)", candidate, re.MULTILINE
        )
        if header and int(header.group(1)) == target_step and re.search(
            rf"^\s*-4\s+{field}\b", candidate, re.MULTILINE
        ):
            block = candidate
            break
    if block is None:
        raise AssertionError(f"FRD analysis step {target_step} is missing {field}")
    match = re.search(rf"^\s*-4\s+{field}\b.*$", block, re.MULTILINE)
    assert match is not None
    data = block[match.end():].split(" -3", 1)[0]
    values = {}
    for node, row in re.findall(r"^\s*-1\s+(\d+)(.*)$", data, re.MULTILINE):
        values[int(node)] = [float(value) for value in re.findall(FLOAT, row)]
    if expected_nodes is None:
        expected_nodes = {1, 2, 3, 4}
    if set(values) != expected_nodes:
        raise AssertionError(
            f"FRD step {step + 1} {field} nodes {set(values)} "
            f"do not match expected nodes {expected_nodes}: {values}"
        )
    return values


def close(actual: float, expected: float, tolerance: float, description: str) -> None:
    if abs(actual - expected) > tolerance:
        raise AssertionError(
            f"{description}: got {actual:.9g}, expected {expected:.9g} "
            f"(tolerance {tolerance:g})"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path, help="CalculiX executable")
    args = parser.parse_args()
    executable = args.ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-analytical-s4-") as temp:
        work = Path(temp)
        native_input = (HERE / f"{CASE}.inp").read_text()
        outputs: dict[str, str] = {}
        frds: dict[str, str] = {}
        for job, deck in (
            (CASE, native_input),
            ("form_mitc_s4", native_input.replace(
                ",FORM=MITC4+", ",FORM=MITC")),
            ("legacy_s4_reference", native_input.replace(",FORM=MITC4+", "")),
        ):
            (work / f"{job}.inp").write_text(deck)
            result = subprocess.run(
                [str(executable), job], cwd=work, capture_output=True, text=True, check=False
            )
            if result.returncode != 0 or "Job finished" not in result.stdout:
                raise AssertionError(
                    f"{job} solver run failed (exit {result.returncode})\n"
                    f"{result.stdout}\n{result.stderr}"
                )
            outputs[job] = result.stdout
            frds[job] = (work / f"{job}.frd").read_text(errors="replace")

        if not re.search(r"degrees of freedom per node:\s+6", outputs[CASE]):
            raise AssertionError("native S4 did not activate six degrees of freedom per node")
        for job, frd in frds.items():
            if not re.search(r"^\s*-1\s+1\s+9\s+0\s+1\s*$", frd, re.MULTILINE):
                raise AssertionError(f"{job}: expected direct four-node shell FRD topology")
            if not re.search(r"^\s*-2\s+1\s+2\s+3\s+4\s*$", frd, re.MULTILINE):
                raise AssertionError(f"{job}: expected the original four-node connectivity")
            if len(re.findall(r"^\s*1PSTEP\s", frd, re.MULTILINE)) != 16:
                raise AssertionError(
                    f"{job}: expected eight output fields in each of two steps"
                )

        # Step 1: a symmetric pair of x forces generates uniform extension.
        # Total force=100 N, area=0.1 mm^2, so sigma_x=1000 MPa.
        # Plane stress gives eps_x=0.004333333 and sigma_y=300 MPa.
        # Step 2: the load turns to y; free drill rotation follows gamma/2.
        # Total shear force=100 N gives tau_xy=1000 MPa and gamma_xy=0.012381.
        for job, frd in frds.items():
            step1_disp = field_values(frd, 0, "DISP")
            step1_stress = field_values(frd, 0, "STRESS")
            step1_smid = field_values(frd, 0, "STRMID")
            step1_sneg = field_values(frd, 0, "STRNEG")
            step1_spos = field_values(frd, 0, "STRPOS")
            step1_strain = field_values(frd, 0, "TOSTRAIN")
            step2_disp = field_values(frd, 1, "DISP")
            step2_stress = field_values(frd, 1, "STRESS")
            step2_smid = field_values(frd, 1, "STRMID")
            step2_sneg = field_values(frd, 1, "STRNEG")
            step2_spos = field_values(frd, 1, "STRPOS")
            step2_strain = field_values(frd, 1, "TOSTRAIN")
            step1_force = field_values(frd, 0, "FORC")
            step2_force = field_values(frd, 1, "FORC")

            for node in (2, 3):
                close(step1_disp[node][0], 4.333333e-3, 2.e-8, f"{job} step 1 node {node} U1")
                close(step1_stress[node][0], 1000.0, 0.1,
                      f"{job} step 1 node {node} SXX")
                close(step1_stress[node][1], 300.0, 0.1,
                      f"{job} step 1 node {node} SYY")
                if job != "legacy_s4_reference":
                    for values, field in ((step1_smid, "SMID"),
                                          (step1_sneg, "SNEG"),
                                          (step1_spos, "SPOS")):
                        close(values[node][0], 1000.0, 0.1,
                              f"{job} step 1 node {node} {field} SXX")
                        close(values[node][1], 300.0, 0.1,
                              f"{job} step 1 node {node} {field} SYY")
                close(step1_strain[node][0], 4.333333e-3, 5.e-7, f"{job} step 1 node {node} EXX")
                close(step1_strain[node][2], -1.857143e-3, 2.e-7, f"{job} step 1 node {node} EZZ")
                close(step1_force[node][0], 50.0, 0.1, f"{job} step 1 node {node} FX")

                close(step2_disp[node][1], 1.238095e-2, 1.e-7, f"{job} step 2 node {node} U2")
                close(step2_stress[node][3], 1000.0, 0.1,
                      f"{job} step 2 node {node} SXY")
                if job == CASE:
                    close(step2_disp[node][5], 6.190476e-3, 5.e-8,
                          f"{job} step 2 node {node} free drilling rotation")
                if job != "legacy_s4_reference":
                    for values, field in ((step2_smid, "SMID"),
                                          (step2_sneg, "SNEG"),
                                          (step2_spos, "SPOS")):
                        close(values[node][3], 1000.0, 0.1,
                              f"{job} step 2 node {node} {field} SXY")
                close(step2_strain[node][3], 6.190476e-3, 5.e-7, f"{job} step 2 node {node} EXY tensor")
                close(step2_force[node][1], 50.0, 0.1, f"{job} step 2 node {node} FY")

            for node in (1, 4):
                close(step1_force[node][0], -50.0, 0.1, f"{job} step 1 support node {node} FX")
                close(step2_force[node][1], -50.0, 0.1, f"{job} step 2 support node {node} FY")

        # A small out-of-plane tip load bends the shell through its thickness.
        # Reversing the element normal must exchange the two face fields while
        # leaving the midsurface field unchanged.
        bending = """*HEADING
MITC4+ bending stress-output orientation probe
*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
*ELEMENT,TYPE=S4,ELSET=SHELL
1,1,2,3,4
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC4+
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
4,1,6,0.
*STEP
*STATIC
1.,1.,1.e-6,1.
*CLOAD
2,3,0.001
3,3,0.001
*EL FILE,OUTPUT=2D
S,SMID,SNEG,SPOS
*END STEP
"""
        bending_results: dict[str, dict[str, dict[int, list[float]]]] = {}
        for job, deck in (
            ("bending_s4_normal", bending),
            ("bending_s4_reversed", bending.replace(
                "1,1,2,3,4", "1,1,4,3,2", 1)),
        ):
            (work / f"{job}.inp").write_text(deck)
            run = subprocess.run(
                [str(executable), job], cwd=work,
                capture_output=True, text=True, check=False
            )
            if run.returncode != 0 or "Job finished" not in run.stdout:
                raise AssertionError(
                    f"{job} solver run failed\n{run.stdout}\n{run.stderr}"
                )
            frd = (work / f"{job}.frd").read_text(errors="replace")
            bending_results[job] = {
                field: field_values(frd, 0, field)
                for field in ("STRMID", "STRNEG", "STRPOS")
            }

        normal = bending_results["bending_s4_normal"]
        reversed_faces = bending_results["bending_s4_reversed"]
        for node in range(1, 5):
            for component in range(6):
                # FRD order SXX SYY SZZ SXY SYZ SZX. In-plane bending stress
                # vanishes at midsurface and is odd through the thickness;
                # transverse shear is constant: F/A = 0.002/0.1.
                shear = 0.02 if component == 5 else 0.0
                close(normal["STRMID"][node][component], shear, 1.e-7,
                      f"bending node {node} SMID component {component + 1}")
                close(normal["STRNEG"][node][component],
                      2.0 * shear - normal["STRPOS"][node][component], 1.e-5,
                      f"bending node {node} opposite face stress component {component + 1}")
                close(normal["STRNEG"][node][component],
                      reversed_faces["STRPOS"][node][component], 1.e-5,
                      f"reversed orientation node {node} SNEG/SPOS component {component + 1}")
                close(normal["STRPOS"][node][component],
                      reversed_faces["STRNEG"][node][component], 1.e-5,
                      f"reversed orientation node {node} SPOS/SNEG component {component + 1}")
            if max(abs(x) for x in normal["STRNEG"][node]) < 0.1:
                raise AssertionError(
                    f"bending node {node}: expected nonzero face stress"
                )

        mixed = """*HEADING
FORM=MITC mixed S3/S4 section dispatch
*NODE
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,2.,0.,0.
6,2.,1.,0.
*ELEMENT,TYPE=S4,ELSET=MIXED
1,1,2,3,4
*ELEMENT,TYPE=S3,ELSET=MIXED
2,2,5,3
*SHELL SECTION,ELSET=MIXED,MATERIAL=MAT,FORM=MITC
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
4,1,6,0.
*STEP
*STATIC
*CLOAD
5,1,1.
*NODE FILE
U
*END STEP
"""
        mixed_job = "mixed_form_mitc"
        (work / f"{mixed_job}.inp").write_text(mixed)
        mixed_run = subprocess.run(
            [str(executable), mixed_job], cwd=work,
            capture_output=True, text=True, check=False
        )
        mixed_output = mixed_run.stdout + mixed_run.stderr
        if mixed_run.returncode != 0 or "Job finished" not in mixed_run.stdout:
            raise AssertionError(f"{mixed_job} solver run failed\n{mixed_output}")
        if "FORM=MITC uses EXPANDED" in mixed_output:
            raise AssertionError("FORM=MITC unexpectedly expanded an ordinary S3")

        s3_alias = """*HEADING
FORM=MITC native S3 alias
*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,0.,1.,0.
*ELEMENT,TYPE=S3,ELSET=SHELL
1,1,2,3
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
2,1,6,0.
3,1,2,0.
*STEP
*STATIC
*CLOAD
3,3,1.
*END STEP
"""
        alias_job = "form_mitc_s3_native"
        (work / f"{alias_job}.inp").write_text(s3_alias)
        alias_run = subprocess.run(
            [str(executable), alias_job], cwd=work,
            capture_output=True, text=True, check=False
        )
        alias_output = alias_run.stdout + alias_run.stderr
        if alias_run.returncode != 0 or "Job finished" not in alias_run.stdout:
            raise AssertionError(f"{alias_job} solver run failed\n{alias_output}")
        if not re.search(r"degrees of freedom per node:\s+6", alias_output):
            raise AssertionError("FORM=MITC did not select native MITC3+ for S3")

        strict_job = "strict_mitc4_rejects_s3"
        strict_deck = mixed.replace("FORM=MITC\n", "FORM=MITC4+\n")
        (work / f"{strict_job}.inp").write_text(strict_deck)
        strict_run = subprocess.run(
            [str(executable), strict_job], cwd=work,
            capture_output=True, text=True, check=False
        )
        strict_output = strict_run.stdout + strict_run.stderr
        if "requires ordinary S4" not in strict_output:
            raise AssertionError(
                f"FORM=MITC4+ did not reject the S3 element\n{strict_output}"
            )

        # A tensile force on the positive shell reference surface produces
        # the same result as its force-plus-moment equivalent on the midsurface.
        eccentric = """*HEADING
MITC4+ eccentric reference-surface tensile load
*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
*ELEMENT,TYPE=S4,ELSET=SHELL
1,1,2,3,4
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC4+,OFFSET=0.5
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
4,1,6,0.
*STEP
*STATIC
1.,1.,1.e-6,1.
*CLOAD
2,1,50.
3,1,50.
*NODE FILE,OUTPUT=2D
U
*END STEP
"""
        equivalent = eccentric.replace(",OFFSET=0.5", "").replace(
            "2,1,50.\n3,1,50.", "2,1,50.\n2,5,2.5\n3,1,50.\n3,5,2.5"
        )
        eccentric_results: dict[str, dict[int, list[float]]] = {}
        for job, deck in (("eccentric_offset", eccentric),
                          ("equivalent_midsurface", equivalent)):
            (work / f"{job}.inp").write_text(deck)
            run = subprocess.run(
                [str(executable), job], cwd=work,
                capture_output=True, text=True, check=False
            )
            if run.returncode != 0 or "Job finished" not in run.stdout:
                raise AssertionError(
                    f"{job} solver run failed\n{run.stdout}\n{run.stderr}"
                )
            eccentric_results[job] = field_values(
                (work / f"{job}.frd").read_text(errors="replace"), 0, "DISP"
            )
        for node in range(1, 5):
            offset_dofs = eccentric_results["eccentric_offset"][node]
            midsurface_dofs = offset_dofs.copy()
            midsurface_dofs[0] -= 0.05 * offset_dofs[4]
            midsurface_dofs[1] += 0.05 * offset_dofs[3]
            for dof in range(6):
                close(
                    midsurface_dofs[dof],
                    eccentric_results["equivalent_midsurface"][node][dof],
                    1.e-7,
                    f"eccentric load equivalence node {node} DOF {dof + 1}",
                )

        nlgeom = """*HEADING
MITC4+ total-Lagrangian bending and stress recovery
*NODE,NSET=ALLNODES
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
*ELEMENT,TYPE=S4,ELSET=SHELL
1,1,2,3,4
*SHELL SECTION,ELSET=SHELL,MATERIAL=MAT,FORM=MITC4+
0.1
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,6,0.
4,1,6,0.
*STEP,NLGEOM=YES
*STATIC
1.,1.,1.e-6,1.
*CLOAD
2,3,0.001
3,3,0.001
*NODE FILE,OUTPUT=2D
U
*EL FILE,OUTPUT=2D
S,SMID,SNEG,SPOS
*END STEP
"""
        nl_job = "mitc4p_nlgeom_bending"
        (work / f"{nl_job}.inp").write_text(nlgeom)
        nl_run = subprocess.run(
            [str(executable), nl_job], cwd=work,
            capture_output=True, text=True, check=False
        )
        if nl_run.returncode != 0 or "Job finished" not in nl_run.stdout:
            raise AssertionError(
                f"{nl_job} solver run failed\n{nl_run.stdout}\n{nl_run.stderr}"
            )
        nl_frd = (work / f"{nl_job}.frd").read_text(errors="replace")
        nl_disp = field_values(nl_frd, 0, "DISP")
        nl_neg = field_values(nl_frd, 0, "STRNEG")
        nl_pos = field_values(nl_frd, 0, "STRPOS")
        if not all(abs(value) < 1.e6 for row in nl_disp.values() for value in row):
            raise AssertionError(f"nonlinear S4 displacements are invalid: {nl_disp}")
        if max(abs(x) for row in nl_neg.values() for x in row) < 0.1:
            raise AssertionError(f"nonlinear S4 bottom-face stress is zero: {nl_neg}")
        if max(abs(x) for row in nl_pos.values() for x in row) < 0.1:
            raise AssertionError(f"nonlinear S4 top-face stress is zero: {nl_pos}")
        for node in range(1, 5):
            for component in range(6):
                # Bending normal/in-plane shear stresses change sign;
                # transverse shear is even through the thickness.
                face_sign = 1 if component in (4, 5) else -1
                close(
                    nl_neg[node][component],
                    face_sign * nl_pos[node][component], 2.e-3,
                    f"nonlinear S4 opposite face stress node {node} "
                    f"component {component + 1}",
                )

        print("PASS native S4 formulation keyword and mixed S3/S4 dispatch")
        print("PASS bending SMID/face stress separation and reversed face ordering")
        print("PASS OFFSET=0.5 tensile load matches the equivalent midsurface moment")
        print("PASS S4 NLGEOM bending convergence and nonlinear face-stress recovery")
        print("  FORM=MITC4+ and FORM=MITC match the analytical native patch")
        print("  FORM=MITC selects native MITC3+ for ordinary S3, including mixed sections")
        print("  FORM=MITC4+ rejects a section that includes S3")
        print("  step 1 uniform extension: U1=0.00433333 mm, SXX=1000 MPa, SYY=300 MPa")
        print("  step 2 uniform shear: U2=0.0123810 mm, SXY=1000 MPa")
    print("  DISP/FORC/SMID/SNEG/SPOS/TOSTRAIN records are present at shell nodes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
