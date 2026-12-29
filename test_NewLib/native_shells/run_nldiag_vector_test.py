#!/usr/bin/env python3
"""Check opt-in Newton vector capture and numerical-path neutrality."""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path


MODEL = """*NODE,NSET=ALLNODES
1,0,0,0.
2,1,0,0.
3,1,1,0.
4,0,1,0.
5,0,0,1.
6,1,0,1.
7,1,1,1.
8,0,1,1.
*ELEMENT,TYPE=C3D8,ELSET=SOLID
1,1,2,3,4,5,6,7,8
*SOLID SECTION,ELSET=SOLID,MATERIAL=MAT
,
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*BOUNDARY
1,1,3,0.
2,1,3,0.
3,1,3,0.
4,1,3,0.
"""


def deck(vectors: bool, diagnostics: bool = True) -> str:
    settings = "NONLINEAR_DIAGNOSTICS=ON\n" if diagnostics else ""
    if vectors:
        settings += "NONLINEAR_DIAGNOSTIC_VECTORS=ON\n"
    return (
        "*HEADING\nNewton vector diagnostics test\n" + MODEL +
        "*EXPERIMENTAL\n" + settings +
        "*STEP,NLGEOM=YES\n*STATIC\n1.,1.,1.e-6,1.\n"
        "*CLOAD\n7,3,0.001\n*NODE PRINT,NSET=ALLNODES\nU\n*END STEP\n"
    )


def run(executable: Path, folder: Path, job: str, vectors: bool,
        diagnostics: bool = True) -> bool:
    (folder / f"{job}.inp").write_text(deck(vectors, diagnostics))
    result = subprocess.run([str(executable), job], cwd=folder,
                            capture_output=True, text=True, check=False)
    if result.returncode and "*ERROR: too many cutbacks" not in result.stdout:
        raise AssertionError(f"{job} failed\n{result.stdout}\n{result.stderr}")
    return "Job finished" in result.stdout


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    executable = parser.parse_args().ccx.resolve()
    if not executable.is_file():
        parser.error(f"CalculiX executable does not exist: {executable}")

    with tempfile.TemporaryDirectory(prefix="ccx-nldiag-vectors-") as temp:
        folder = Path(temp)
        disabled_finished = run(executable, folder, "disabled", False, False)
        if (folder / "disabled.nldiag.jsonl").exists():
            raise AssertionError("primary diagnostics were written while disabled")
        if (folder / "disabled.nldiag_vectors.jsonl").exists():
            raise AssertionError("vector sidecar was written while diagnostics were disabled")

        plain_finished = run(executable, folder, "plain", False)
        metadata = json.loads((folder / "plain.nldiag.jsonl").read_text().splitlines()[0])
        if metadata.get("newton_vector_sidecar_enabled") is not False:
            raise AssertionError("vector sidecar was reported enabled by default")
        if (folder / "plain.nldiag_vectors.jsonl").exists():
            raise AssertionError("vector sidecar was written when not requested")

        vectors_finished = run(executable, folder, "vectors", True)
        if disabled_finished != plain_finished or plain_finished != vectors_finished:
            raise AssertionError("vector capture changed job completion status")
        sidecar = folder / "vectors.nldiag_vectors.jsonl"
        if not sidecar.is_file():
            raise AssertionError("opt-in vector sidecar was not created")
        records = [json.loads(line) for line in sidecar.read_text().splitlines()]
        corrections = [r for r in records if r["phase"] == "correction"]
        residuals = [r for r in records if r["phase"] == "assembled_residual"]
        if not corrections or not residuals:
            raise AssertionError("expected correction and residual vector records")
        for record in records:
            n = record["equation_count"]
            if len(record["equation_dofs"]) != n:
                raise AssertionError("equation-to-global-DOF map has wrong length")
            if record["phase"] == "correction":
                if len(record["correction"]) != n:
                    raise AssertionError("correction vector has wrong length")
                if len(record["base_state"]) != record["field_stride"] * record["node_count"]:
                    raise AssertionError("base state has wrong length")
            else:
                if len(record["residual"]) != n:
                    raise AssertionError("residual vector has wrong length")
                if len(record["external_force"]) != n or len(record["internal_force"]) != n:
                    raise AssertionError("assembled force vectors have wrong length")
                if len(record["trial_state"]) != record["field_stride"] * record["node_count"]:
                    raise AssertionError("trial state has wrong length")
                mismatch = max(
                    (abs(r - (ext - internal)) for r, ext, internal in zip(
                        record["residual"], record["external_force"],
                        record["internal_force"])),
                    default=0.0,
                )
                if mismatch > 1.e-10:
                    raise AssertionError("residual is not external minus internal force")

        iteration_records = [
            json.loads(line)
            for line in (folder / "vectors.nldiag.jsonl").read_text().splitlines()
        ]
        iteration_norms = {
            (r["step"], r["increment"], r["attempt"], r["newton_iteration"]):
            r["global_residual_norm"]
            for r in iteration_records if r.get("event") == "iteration"
        }
        for record in residuals:
            key = (record["step"], record["increment"], record["attempt"],
                   record["newton_iteration"])
            norm = sum(value * value for value in record["residual"]) ** 0.5
            if key not in iteration_norms or abs(norm - iteration_norms[key]) > max(1.e-12, norm * 1.e-12):
                raise AssertionError("captured residual does not match JSONL norm")

        plain_records = [
            json.loads(line)
            for line in (folder / "plain.nldiag.jsonl").read_text().splitlines()
        ]
        vector_records = iteration_records
        if len(plain_records) != len(vector_records):
            raise AssertionError("vector capture changed primary diagnostics count")
        for plain_record, vector_record in zip(plain_records, vector_records):
            plain_record.pop("newton_vector_sidecar_enabled", None)
            vector_record.pop("newton_vector_sidecar_enabled", None)
            if plain_record != vector_record:
                raise AssertionError("vector capture changed the solver diagnostics")

    print("PASS Newton correction/residual vector capture is opt-in")
    print("PASS diagnostics-disabled runs create neither JSONL file")
    print("PASS captured equation maps and state/vector lengths are consistent")
    print("PASS assembled residual matches external minus internal force")
    print("PASS vector capture leaves the solver path and diagnostics unchanged")
    if not vectors_finished:
        print("NOTE this fixture reaches the existing cutback limit; "
              "this test validates diagnostics capture, not convergence")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
