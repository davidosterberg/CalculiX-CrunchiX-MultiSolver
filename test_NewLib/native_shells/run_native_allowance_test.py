#!/usr/bin/env python3
"""Room for the expansion of shells is reserved for expanded shells only.

Separate S4 plates, each with its own section: native (FORM=MITC) or expanded.
The number of reserved nodes follows the expanded plates, and every plate has
the same displacements as in a model with plates of one kind only."""
import argparse
import pathlib
import re
import subprocess
import tempfile

N = 6
FULL = 64 * N * N          # reserved per expanded plate: 64 nodes per element


def deck(forms):
    node = lambda i, j, s: 1 + i + (N + 1) * j + 1000 * s
    nodes, elements, fix, load = [], [], [], []
    for s in range(len(forms)):
        nodes += [f"{node(i, j, s)},{i},{j},{5 * s}" for j in range(N + 1) for i in range(N + 1)]
        elements += [",".join(map(str, (1 + i + N * j + 1000 * s, node(i, j, s), node(i + 1, j, s),
                                       node(i + 1, j + 1, s), node(i, j + 1, s))))
                     for j in range(N) for i in range(N)]
        fix += [f"{node(0, j, s)},1,6" for j in range(N + 1)]
        load += [f"{node(N, j, s)},{k},.01" for j in range(N + 1) for k in (3, 5)]
    lines = ["*NODE,NSET=NALL", *nodes, "*ELEMENT,TYPE=S4,ELSET=EALL", *elements]
    for s in range(len(forms)):
        # the same elements in a range and in a set of sets
        lines += [f"*ELSET,ELSET=R{s},GENERATE", f"{1000 * s + 1},{1000 * s + N * N},1",
                  f"*ELSET,ELSET=P{s}", f"R{s}"]
    lines += ["*MATERIAL,NAME=M", "*ELASTIC", "210000,.3"]
    for s, form in enumerate(forms):
        lines += [f"*SHELL SECTION,ELSET=P{s},MATERIAL=M" + (",FORM=MITC" if form == "native" else ""), ".1"]
    lines += ["*BOUNDARY", *fix, "*STEP", "*STATIC", "*CLOAD", *load,
              "*NODE PRINT,NSET=NALL", "U", "*END STEP"]
    return "\n".join(lines) + "\n"


def run(ccx, forms):
    with tempfile.TemporaryDirectory() as d:
        pathlib.Path(d, "a.inp").write_text(deck(forms))
        p = subprocess.run([ccx, "-i", "a"], cwd=d, capture_output=True, text=True, timeout=120)
        assert p.returncode == 0, f"{forms}: exit {p.returncode}\n{p.stdout[-1500:]}"
        dat = pathlib.Path(d, "a.dat").read_text()
    rows = (line.split() for line in dat.split("displacements", 1)[1].splitlines()[1:])
    u = {int(r[0]): [float(x) for x in r[1:4]] for r in rows if len(r) >= 4}
    assert len(u) == len(forms) * (N + 1) ** 2, f"{forms}: {len(u)} nodes in the output"
    reserved = int(re.search(r"node numbers \(with expansion\): +(\d+)", p.stdout)[1])
    highest = int(re.search(r"nodes: +\d+ +\(highest number +(\d+)\)", p.stdout)[1])
    return u, reserved - highest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True)
    ccx = str(pathlib.Path(parser.parse_args().ccx).resolve())
    plate = {form: run(ccx, [form])[0] for form in ("native", "expanded")}
    for forms in (["native"] * 3, ["expanded"] * 3, ["native", "expanded", "native"],
                  ["expanded", "native", "native", "native"]):
        u, extra = run(ccx, forms)
        n = forms.count("expanded")
        assert FULL * n <= extra < FULL * n * 1.5 + 100, f"{forms}: room for {extra} more nodes"
        for s, form in enumerate(forms):
            for node, ref in plate[form].items():
                for a, b in zip(u[node + 1000 * s], ref):
                    assert abs(a - b) <= 1e-5 * max(1.0, abs(b)), f"{forms}: plate {s} node {node}: {a} {b}"
        print(f"PASS {', '.join(forms)}: room for {extra} more nodes, same displacements")


if __name__ == "__main__":
    main()
