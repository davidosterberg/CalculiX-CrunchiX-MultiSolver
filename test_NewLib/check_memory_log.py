#!/usr/bin/env python3
"""Counts, gap hint and memory table in the log file (src/memlog.c).

usage: check_memory_log.py <ccxe>"""
import pathlib
import re
import subprocess
import sys
import tempfile

ccx = str(pathlib.Path(sys.argv[1]).resolve())
HIGH = 3000000
DECK = """*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
9,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=E
{number},1,2,3,4,5,6,7,9
*MATERIAL,NAME=M
*ELASTIC
210000,.3
*SOLID SECTION,ELSET=E,MATERIAL=M
*BOUNDARY
1,1,3
2,1,3
3,1,3
4,1,3
{setting}*STEP
*STATIC
*CLOAD
7,3,1
*NODE PRINT,NSET=N
U
*END STEP
*STEP
*STATIC
*CLOAD
7,3,2
*END STEP
""".replace("*NODE\n", "*NODE,NSET=N\n", 1)


def run(number, setting=""):
    with tempfile.TemporaryDirectory() as d:
        pathlib.Path(d, "a.inp").write_text(DECK.format(number=number, setting=setting))
        # a file: the order of the lines depends on the kind of output
        with open(pathlib.Path(d, "log"), "w") as out:
            p = subprocess.run([ccx, "-i", "a"], cwd=d, stdout=out, timeout=300)
        dat = pathlib.Path(d, "a.dat")
        return p.returncode, pathlib.Path(d, "log").read_text(), dat.read_text() if dat.exists() else ""


failed = 0


def check(name, ok):
    global failed
    print("ok    " if ok else "FAILED", name)
    failed += not ok


on = "*EXPERIMENTAL\nMEMORY_LOG=ON\n"
code, log, dat = run(1)
check("run without settings", code == 0 and dat.strip())
check("node count", re.search(r"nodes: +8 +\(highest number +9\)", log))
check("element count", re.search(r"elements: +1 +\(highest number +1\)", log))
check("no gap hint without gaps", "gaps in the element" not in log)
check("peak memory", re.search(r"Peak memory of the whole program: +\d+\.\d+ GB", log))
check("no table by default", "element results" not in log)
# lines of Fortran and C in the order in which they happen
order = ["The input deck contains", "estimated upper bounds", "STEP            1",
         "number of equations", "STEP            2",
         "Job finished", "Peak memory", "Total CalculiX Time"]
places = [log.find(text) for text in order]
check("lines in the right order", -1 not in places and places == sorted(places))
code, log, same = run(1, on)
check("table with MEMORY_LOG=ON", code == 0 and "element results" in log and "other arrays" in log)
check("results are the same", same == dat)
code, log, same = run(HIGH, on)
check("element count with gaps", re.search(r"elements: +1 +\(highest number +%d\)" % HIGH, log))
check("gap hint", "the gaps in the element numbering can take up to" in log)
m = re.search(r"element results +([\d.]+) GB +([\d.]+) GB", log)
check("reserved much more than needed", m and float(m[1]) > 1. and float(m[2]) < .01)
check("results with gaps are the same", code == 0 and same == dat)
code, log, _ = run(1, "*EXPERIMENTAL\nMEMORY_LOG=MAYBE\n")
check("wrong setting stops", code != 0 and "invalid MEMORY_LOG=MAYBE" in log)
sys.exit(1 if failed else 0)
