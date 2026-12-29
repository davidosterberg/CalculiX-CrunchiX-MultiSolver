#!/usr/bin/env python3
"""Check distribution identity, run manifests and build-time Git provenance."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def command(args, cwd, accepted=(0,)):
    result = subprocess.run([str(x) for x in args], cwd=cwd, capture_output=True,
                            text=True, timeout=60,
                            env=dict(os.environ, OMP_NUM_THREADS="1"))
    assert result.returncode in accepted, result.stdout + result.stderr
    return result.stdout + result.stderr


def metadata(folder):
    cmake, git = shutil.which("cmake"), shutil.which("git")
    assert cmake and git, "CMake and Git are required for identity generator checks"
    source = folder / "source"
    source.mkdir()
    command([git, "init", "--quiet"], source)
    (source / "tracked.txt").write_text("baseline\n")
    command([git, "add", "tracked.txt"], source)
    def commit():
        command([git, "-c", "user.name=Identity Test", "-c", "user.email=test@example.invalid",
                 "-c", "core.hooksPath=" + str(folder / "no-hooks"),
                 "commit", "--quiet", "-m", "Test provenance"], source)
    commit()
    settings, header = folder / "settings.cmake", folder / "identity.h"
    def generate(directory=source):
        # Exercise escaping in C strings too, not only the default name.
        settings.write_text(
            f'set(CCX_IDENTITY_SOURCE_DIR [==[{directory.as_posix()}]==])\n'
            f'set(CCX_IDENTITY_HEADER [==[{header.as_posix()}]==])\n'
            f'set(CCX_IDENTITY_GIT [==[{Path(git).as_posix()}]==])\n'
            'set(CCX_PRODUCT_NAME [==[Name "quoted" \\ backslash]==])\n')
        command([cmake, f"-DSETTINGS={settings}", "-P", ROOT / "cmake/WriteIdentity.cmake"], folder)
        return header.read_text()
    clean = generate()
    revision = command([git, "rev-parse", "HEAD"], source).strip()
    assert f'#define CCX_SOURCE_REVISION "{revision}"' in clean
    assert '#define CCX_SOURCE_STATE "clean"' in clean
    assert r'Name \"quoted\" \\ backslash' in clean
    mtime = header.stat().st_mtime_ns
    assert generate() == clean and header.stat().st_mtime_ns == mtime
    (source / "tracked.txt").write_text("modified\n")
    assert '#define CCX_SOURCE_STATE "dirty"' in generate()
    command([git, "add", "tracked.txt"], source)
    assert '#define CCX_SOURCE_STATE "dirty"' in generate()
    commit()
    updated = generate()
    assert updated != clean and '#define CCX_SOURCE_STATE "clean"' in updated
    (source / "untracked.txt").write_text("untracked\n")
    assert '#define CCX_SOURCE_STATE "dirty"' in generate()
    # An archive nested inside another Git repository must not claim its HEAD.
    archive = source / "archive"
    archive.mkdir()
    unknown = generate(archive)
    assert '#define CCX_SOURCE_REVISION "unknown"' in unknown
    assert '#define CCX_SOURCE_STATE "unknown"' in unknown
    print("PASS build-time identity: clean/staged/unstaged/untracked/new commit/archive/escaping")


def runtime(exe, folder, product, version, executable_name):
    # The inherited -v path calls Fortran stop(), which exits with 201.
    log = command([exe, "-v"], folder, accepted=(0, 201))
    assert f"{product} {version} ({executable_name})" in log, log
    assert re.search(r"Source revision: ([0-9a-f]{40,64}|unknown) \((clean|dirty|unknown)\)", log)
    assert "This is Version 2.24" in log  # Keep the inherited version marker.
    assert "MultiSolver edition" in log
    assert "Direct solvers:" in log
    compatibility = exe.with_name("CalculiX" + exe.suffix)
    assert compatibility.is_file()
    assert hashlib.sha256(exe.read_bytes()).digest() == hashlib.sha256(compatibility.read_bytes()).digest()
    for label, runner in (("primary", exe), ("compatibility", compatibility)):
        case = folder / label
        case.mkdir()
        shutil.copyfile(ROOT / "test/simplebeam.inp", case / "beam.inp")
        output = command([runner, "beam"], case)
        assert "Job finished" in output and "*ERROR" not in output
        assert f"{product} {version} ({executable_name})" in output
        manifest = json.loads((case / "beam.build.json").read_text())
        assert manifest["schema_version"] == 1
        assert manifest["product"] == product and manifest["product_version"] == version
        assert manifest["executable_name"] == executable_name
        assert manifest["calculix_version"] == "2.24"
        assert manifest["source_revision"] in log
        assert manifest["source_state"] in ("clean", "dirty", "unknown")
        assert manifest["direct_solvers"] and manifest["default_direct_solver"]
        assert manifest["c_compiler"] and manifest["fortran_compiler"]
        assert manifest["openmp"] in ("ON", "OFF")
        frd = (case / "beam.frd").read_text()
        assert any("UPGM" in line and product[:48] in line for line in frd.splitlines())
        assert any("UVERSION" in line and version[:48] in line for line in frd.splitlines())
        assert not (case / "beam.nldiag.jsonl").exists()
    assert (folder / "primary/beam.dat").read_bytes() == (folder / "compatibility/beam.dat").read_bytes()
    print("PASS runtime identity: -v/banner/FRD/build manifest/compatibility executable")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--product", default="CalculiX Enhanced")
    parser.add_argument("--version", default="0.1.0-dev")
    parser.add_argument("--executable-name", default="ccx_enh")
    args = parser.parse_args()
    approved = Path(os.environ.get("LOCALAPPDATA", "")) / "Temp/opencode"
    with tempfile.TemporaryDirectory(prefix="ccx-identity-", dir=approved if approved.is_dir() else None) as temp:
        folder = Path(temp)
        metadata(folder)
        runtime(args.ccx.resolve(), folder, args.product, args.version, args.executable_name)


if __name__ == "__main__":
    main()
