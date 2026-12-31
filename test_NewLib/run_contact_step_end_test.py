#!/usr/bin/env python3
"""Check that the face-to-face pressure check does not skip the last increment.

contact12 takes 100 increments of 1.E-8 and ends with a negative contact
pressure, which appends one recovery increment at the end of the step. The
pressure is negative after increment 99 too, where no recovery may be started.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

LAST = -4.195650E-04  # test/contact12.dat.ref


def run(ccx, deck, settings=""):
    with tempfile.TemporaryDirectory(prefix="ccx_step_end_") as folder:
        Path(folder, "job.inp").write_text(settings + deck)
        result = subprocess.run([str(ccx), "job"], cwd=folder, text=True,
                                capture_output=True, timeout=60,
                                env=dict(os.environ, OMP_NUM_THREADS="1"))
        log = result.stdout + result.stderr
        assert result.returncode == 0, log[-3000:]
        lines = Path(folder, "job.dat").read_text().split("\n")
    times, values = [], []
    for line in lines:
        if "displacements" in line:
            times.append(float(line.split()[-1]))
        elif re.match(r"\s+24\s", line):
            values.append(float(line.split()[-1]))
    assert len(times) == len(values), (len(times), len(values))
    return times, values, log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    args = parser.parse_args()
    ccx, deck = args.ccx.resolve(), args.input.read_text()

    expected = [i * 1.e-8 for i in range(1, 101)] + [1.e-6]
    for settings in ("", "*COMPATIBILITY\nVERSION=2.24\n",
                     "*EXPERIMENTAL\nNONLINEAR_DIAGNOSTICS=ON\n"):
        times, values, log = run(ccx, deck, settings)
        assert len(times) == len(expected), (settings, len(times))
        assert all(abs(a - b) < 1.e-12 for a, b in zip(times, expected)), times
        # The recovery increment has no duration: it must not move the node.
        for value in values[-2:]:
            assert abs(value - LAST) < 1.e-4 * abs(LAST), (settings, values[-3:])
        assert log.count("pressure ratio (") == 1, settings
        assert log.count("pressure recovery increment is appended") == 1, settings

    print("contact step end tests passed")


if __name__ == "__main__":
    main()
