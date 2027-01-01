#!/usr/bin/env python3
"""One *DLOAD line with label P on a set of native and expanded shells.

Separate clamped plates, native (FORM=MITC) or expanded, in one element set.
Every order of the plates must give the displacements that separate lines for
each plate give, in two steps, and a later line for one plate must replace
the pressure of the line for the whole set.

P2 reverses the pressure on all shells of a set with native shells. In a set of
expanded shells only the number is ignored, as it always was."""
import argparse
import itertools
import pathlib
import subprocess
import tempfile

N = 4


def deck(forms, kind, loads, generate, solid=False):
    node = lambda i, j, s: 1 + i + (N + 1) * j + 1000 * s
    nodes, elements, fix = [], [[] for _ in forms], []
    for s in range(len(forms)):
        nodes += [f"{node(i, j, s)},{i},{j},{5 * s}" for j in range(N + 1) for i in range(N + 1)]
        fix += [f"{node(0, j, s)},1,6" for j in range(N + 1)]
        for j in range(N):
            for i in range(N):
                q = node(i, j, s), node(i + 1, j, s), node(i + 1, j + 1, s), node(i, j + 1, s)
                elements[s] += [q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]
    lines = ["*NODE,NSET=NALL", *nodes]
    if solid:
        lines += [f"{9001 + k},{x},{y},{z}" for k, (x, y, z) in enumerate(
            (x, y, z) for z in (-9, -8) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1)))]
        lines += ["*ELEMENT,TYPE=C3D8,ELSET=SOLID", "9001," + ",".join(str(9001 + k) for k in range(8))]
    for s, group in enumerate(elements):
        lines += [f"*ELEMENT,TYPE={kind},ELSET=P{s}"]
        lines += [f"{1000 * s + k + 1}," + ",".join(map(str, q)) for k, q in enumerate(group)]
    if generate:       # one range is stored as start, end, increment
        for s, group in enumerate(elements):
            lines += ["*ELSET,ELSET=ALL,GENERATE", f"{1000 * s + 1},{1000 * s + len(group)},1"]
    else:
        lines += ["*ELSET,ELSET=ALL", *(f"P{s}" for s in range(len(forms)))]
    if solid:
        lines += ["*ELSET,ELSET=ALL", "SOLID", "*SOLID SECTION,ELSET=SOLID,MATERIAL=M"]
    lines += ["*MATERIAL,NAME=M", "*ELASTIC", "210000,.3"]
    for s, form in enumerate(forms):
        lines += [f"*SHELL SECTION,ELSET=P{s},MATERIAL=M" + (",FORM=MITC" if form == "native" else ""), ".1"]
    lines += ["*BOUNDARY", *fix] + ([f"{9001 + k},1,3" for k in range(4)] if solid else [])
    for step in loads:
        lines += ["*STEP", "*STATIC", "*DLOAD", *step, "*NODE PRINT,NSET=NALL", "U", "*END STEP"]
    return "\n".join(lines) + "\n"


def execute(ccx, text):
    with tempfile.TemporaryDirectory() as d:
        pathlib.Path(d, "a.inp").write_text(text)
        p = subprocess.run([ccx, "-i", "a"], cwd=d, capture_output=True, text=True, timeout=120)
        dat = pathlib.Path(d, "a.dat")
        return p, dat.read_text() if dat.exists() else ""


def run(ccx, *args):
    p, dat = execute(ccx, deck(*args))
    assert p.returncode == 0, f"{args}: exit {p.returncode}\n{p.stdout[-1500:]}"
    steps = []
    for block in dat.split("displacements")[1:]:
        rows = (line.split() for line in block.splitlines()[1:])
        steps.append({int(r[0]): [float(x) for x in r[1:4]] for r in rows if len(r) >= 4 and r[0].isdigit()})
    assert len(steps) == len(args[2]) and all(len(u) == len(args[0]) * (N + 1) ** 2 for u in steps), args
    return steps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True)
    ccx = str(pathlib.Path(parser.parse_args().ccx).resolve())
    for kind, generate in itertools.product(("S3", "S4"), (False, True)):
        for forms in itertools.product(("native", "expanded"), repeat=3):
            if len(set(forms)) == 1:
                continue
            plates = range(len(forms))
            together = run(ccx, forms, kind, (["ALL,P,.001"], ["ALL,P,.003"], ["P0,P,.001", "P1,P,.001", "P2,P,.001"]),
                           generate)
            separate = run(ccx, forms, kind, [[f"P{s},P,{p}" for s in plates] for p in (.001, .003, .001)], generate)
            for step, (a, b) in enumerate(zip(together, separate), 1):
                for node in a:
                    for x, y in zip(a[node], b[node]):
                        assert abs(x - y) <= 1e-9 + 1e-6 * abs(y), f"{kind} {forms} step {step} node {node}: {x} {y}"
                for s in plates:      # positive pressure: along the normal, in every plate
                    assert a[1000 * s + N + 1][2] > 1e-4, f"{kind} {forms} step {step} plate {s} is not loaded"
        for forms in itertools.product(("native", "expanded"), repeat=3):
            sign = -1 if "native" in forms else 1
            p, p2 = (run(ccx, forms, kind, ([f"ALL,{label},.001"],), generate)[0] for label in ("P", "P2"))
            for node in p:
                for x, y in zip(p[node], p2[node]):
                    assert abs(sign * x - y) <= 1e-7 + 1e-5 * abs(y), f"{kind} {forms} P2 node {node}: {x} {y}"
        print(f"PASS {kind} {'ranges' if generate else 'list'}: one line for the set equals one line per plate")
    p, _ = execute(ccx, deck(["native"], "S4", (["ALL,P,.001"],), False, True))
    assert p.returncode > 0 and "label P without" in p.stdout, f"solid in the set: exit {p.returncode}"
    print("PASS a solid element in the set of native shells is reported")


if __name__ == "__main__":
    main()
