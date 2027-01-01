#!/usr/bin/env python3
"""A load line for an element set after a line for a facial surface.

Two bars of C3D8 elements; the first line of the card loads a surface of bar A,
the second line an element set of bar B. That must give the same results as two
cards, and as the two lines in the opposite order. *DLOAD, *DSLOAD, *DFLUX,
*FILM and *RADIATE."""
import argparse
import itertools
import pathlib
import subprocess
import tempfile

N = 30          # elements per bar: number/10 is an element as well
CARDS = {       # keyword: (surface line, set line)
    "*DLOAD": ("SA,P,1.", "EB,P2,2."),
    "*DSLOAD": ("SA,P,1.", "EB,P2,2."),
    "*DFLUX": ("SA,S,1.", "EB,S2,2."),
    "*FILM": ("SA,F1,300.,.1", "EB,F2,400.,.2"),
    "*RADIATE": ("SA,R1,300.,.5", "EB,R2,400.,.8"),
}


def deck(cards, heat, generate):
    lines = ["*NODE,NSET=NALL"]
    for b in range(2):
        lines += [f"{1000 * b + 4 * i + k + 1},{i},{y + 5 * b},{z}"
                  for i in range(N + 1) for k, (y, z) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1)))]
    for b, name in enumerate("AB"):
        lines += [f"*ELEMENT,TYPE=C3D8,ELSET=E{name}0"]
        for i in range(N):
            # faces 1 and 2 are the sides at y=b and y=b+1
            n = [1000 * b + 4 * i + k for k in (1, 4, 8, 5, 2, 3, 7, 6)]
            lines += [f"{100 * b + i + 1}," + ",".join(map(str, n))]
        lines += [f"*ELSET,ELSET=E{name},GENERATE", f"{100 * b + 1},{100 * b + N},1"] if generate else \
                 [f"*ELSET,ELSET=E{name}", f"E{name}0"]
    lines += ["*SURFACE,NAME=SA,TYPE=ELEMENT", "EA,S2", "*ELSET,ELSET=EALL", "EA,EB",
              "*MATERIAL,NAME=M", "*ELASTIC", "210000,.3", "*CONDUCTIVITY", "50.",
              "*SOLID SECTION,ELSET=EALL,MATERIAL=M", "*PHYSICAL CONSTANTS,ABSOLUTE ZERO=0.,STEFAN BOLTZMANN=5.67E-8",
              "*INITIAL CONDITIONS,TYPE=TEMPERATURE", "NALL,290.", "*BOUNDARY"]
    lines += [f"{1000 * b + k}," + ("11,11,290." if heat else "1,3") for b in range(2) for k in range(1, 5)]
    lines += ["*STEP", "*HEAT TRANSFER,STEADY STATE" if heat else "*STATIC"]
    for card in cards:
        lines += card
    lines += ["*NODE PRINT,NSET=NALL", "NT" if heat else "U", "*END STEP"]
    return "\n".join(lines) + "\n"


def run(ccx, *args):
    with tempfile.TemporaryDirectory() as d:
        pathlib.Path(d, "a.inp").write_text(deck(*args))
        p = subprocess.run([ccx, "-i", "a"], cwd=d, capture_output=True, text=True, timeout=120)
        assert p.returncode == 0, f"{args[0]}: exit {p.returncode}\n{p.stdout[-800:]}"
        dat = pathlib.Path(d, "a.dat").read_text()
    rows = (line.split() for line in dat.splitlines())
    values = {int(r[0]): [float(x) for x in r[1:]] for r in rows if len(r) > 1 and r[0].isdigit()}
    assert len(values) == 8 * (N + 1), f"{args[0]}: {len(values)} nodes in the output"
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True)
    ccx, failed = str(pathlib.Path(parser.parse_args().ccx).resolve()), 0
    for (key, (surface, group)), generate in itertools.product(CARDS.items(), (False, True)):
        heat = key not in ("*DLOAD", "*DSLOAD")
        ref = run(ccx, [[key, surface], [key, group]], heat, generate)
        start = 290. if heat else 0.
        for b in range(2):        # both bars must really be loaded
            assert max(abs(x - start) for x in ref[1000 * b + 4 * N + 1]) > 1e-3, f"{key}: bar {b} is not loaded"
        for lines in ([surface, group], [group, surface]):
            name = f"{key} {lines} {'range' if generate else 'list'}"
            try:
                u = run(ccx, [[key, *lines]], heat, generate)
                bad = [n for n in ref if any(abs(x - y) > 1e-9 + 1e-6 * abs(y) for x, y in zip(u[n], ref[n]))]
                assert not bad, f"{len(bad)} nodes differ, node {bad[0]}: {u[bad[0]]} {ref[bad[0]]}"
                print("PASS", name)
            except AssertionError as error:
                failed += 1
                print("FAIL", name, error)
    raise SystemExit(failed > 0)


if __name__ == "__main__":
    main()
