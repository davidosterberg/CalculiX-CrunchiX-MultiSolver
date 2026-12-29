#!/usr/bin/env python3
"""Exercise production US3 J2 state and force assembly at several point counts."""
import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path

DECK = """*HEADING
US3 homogeneous J2 uniaxial patch
*NODE,NSET=NALL
1,0.,0.,0.
2,100.,0.,0.
3,0.,100.,0.
*USER ELEMENT,TYPE=US3,NODES=3,INTEGRATION POINTS={count},MAXDOF=6
1,2,3,4,5,6
*ELEMENT,TYPE=US3,ELSET=E
1,1,2,3
*USER SECTION,ELSET=E,MATERIAL=MAT,CONSTANTS=1
1.0,0.0
*MATERIAL,NAME=MAT
*ELASTIC
210000.,0.3
*PLASTIC
250.,0.
300.,0.1
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS=ON
*STEP,NLGEOM
*STATIC
0.01,1.,1.e-8,0.01
*BOUNDARY
1,1,6,0.
2,2,6,0.
3,1,1,0.
3,3,6,0.
2,1,1,0.3
*NODE PRINT,NSET=NALL
U
*EL PRINT,ELSET=E
PEEQ
*EL FILE
S
*END STEP
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ccx', required=True)
    args = parser.parse_args()
    exe = str(Path(args.ccx).resolve())
    with tempfile.TemporaryDirectory(prefix='us3-j2-counts-') as tmp:
        for count in (3, 4, 5, 7, 9, 20):
            work = Path(tmp) / str(count)
            work.mkdir()
            (work / 'patch.inp').write_text(DECK.format(count=count))
            run = subprocess.run([exe, 'patch'], cwd=work, capture_output=True,
                                 text=True, timeout=120)
            if run.returncode:
                raise RuntimeError(f'N={count}: {run.stdout}\n{run.stderr}')
            last = (work / 'patch.sta').read_text().splitlines()[-1].split()
            assert 'U' not in last[2] and abs(float(last[5])-1) < 1e-8, last
            data = (work / 'patch.dat').read_text()
            records = re.findall(r'^\s*1\s+(\d+)\s+([-+\d.Ee]+)\s*$', data, re.M)
            final = records[-count:]
            assert [int(i) for i, _ in final] == list(range(1, count+1)), final
            # Independent homogeneous uniaxial solution: total strain .003,
            # yield stress 250 MPa, E=210000 MPa, hardening slope 500 MPa.
            expected = (210000 * .003 - 250) / (210000 + 500)
            assert all(abs(float(v)-expected) < 1e-9 for _, v in final), final
            diagnostics = [json.loads(line) for line in
                           (work / 'patch.nldiag.jsonl').read_text().splitlines()]
            iterations = [row for row in diagnostics if row.get('event') == 'iteration']
            assert iterations, f'N={count}: missing nonlinear iteration diagnostics'
            assert all(all(key in row for key in
                           ('step', 'increment', 'attempt', 'newton_iteration'))
                       for row in iterations), f'N={count}: missing context fields'
            print(f'PASS N={count}: full load; all {count} PEEQ states match uniaxial solution')


if __name__ == '__main__':
    main()
