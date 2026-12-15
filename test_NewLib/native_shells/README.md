# Native shell regression probes

These single-element US3 probes exercise independent translational and
rotational equation activation, a constant membrane-strain patch response,
an infinitesimal out-of-plane rigid-body motion, and a separate infinitesimal
in-plane rigid rotation through the existing `*USER ELEMENT` path. Displacement
probes are regression checks captured from the current
CalculiX build; the membrane-patch reaction check uses the constant-strain
plane-stress solution. The prescribed rigid motion is infinitesimal and does
not establish finite-rotation objectivity. These tests do not establish
nonlinear tangent accuracy, contact compatibility, or shell/solid coupling.

Run them with an explicit CalculiX executable path:

```bash
python test_NewLib/native_shells/run_us3_tests.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

The runner executes each deck in a temporary working directory and checks
printed displacements, analytical patch reactions, and near-zero reactions for
the rigid-motion probes.

## Single-element stiffness modes

`run_stiffness_mode_check.py` reconstructs each element's linear tangent by
prescribing one unit DOF at a time and collecting all six nodal reaction
components from FRD. It checks tangent symmetry, the six analytical rigid-body
vectors, and positive definiteness on their orthogonal complement. Use a
diagnostic CalculiX executable whose ASCII FRD six-component vectors retain
double precision; the stock writer's float-rounded reactions are not precise
enough to classify the near-zero eigenvalues reliably.

```bash
python test_NewLib/native_shells/run_stiffness_mode_check.py \
  --ccx C:/path/to/CalculiX-hires-frd.exe
```

On a nondegenerate equilateral US3 triangle, all six rigid-body residuals are
below `7e-17` relative to the tangent norm, but the rigid-mode complement has
one additional zero-energy mode (the other 11 modes are positive). US3
therefore does not meet the exact-six-mode acceptance check. On a square US45,
the complement is positive, but the rigid rotation about the shell normal has a
relative residual of about `2.8e-5`, consistent with its artificial drilling
stiffness; it also fails the rigid-mode check. Solver completion is not counted
as a pass.

## Finite-angle and nonlinear tangent status

The infinitesimal rigid-motion probes above do not establish finite-angle
objectivity. A 30-degree rigid-rotation attempt with `NLGEOM=YES` is rejected by
both US3 and US45 during the nonlinear solve with `no second order calculation
for this type of element`. Consequently, finite-angle objectivity and nonlinear
tangent accuracy cannot currently be assessed through these elements' native
nonlinear route.

## Standard S4 comparison probes

`run_s4_tests.py` runs matching single-element S4 probes on the same unit
square, with the same material and thickness as the US45 cases: a constant
membrane-strain response, infinitesimal out-of-plane rigid tilt, and
infinitesimal in-plane rigid rotation. Unlike the US45 smoke runner, it checks
the S4 membrane reactions against the plane-stress reference and checks that
the rigid-motion reactions are near zero.

```bash
python test_NewLib/native_shells/run_s4_tests.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

These are focused linear single-element probes, not a complete S4 verification
suite or proof of finite-rotation objectivity.

## Out-of-plane cantilever bending

`run_out_of_plane_bending.py` models a flat cantilever (length 10, width 2,
thickness 0.1) with a total end moment of 0.01 about the width axis. It compares
the centreline tip deflection with the Euler-Bernoulli reference
`-M*L^2/(2*E*I)`, where `I=width*thickness^3/12`. The default 8-by-2 mesh gives
relative errors of 2.56% (US3), 1.42% (US45), and 3.53% (S4). Refining to
16-by-4 reduces them to 1.68%, 1.30%, and 1.78%, respectively. All pass the
current 5% check, which is an initial linear-bending comparison—not a
finite-rotation or full plate-theory validation.

```bash
python test_NewLib/native_shells/run_out_of_plane_bending.py \
  --ccx build/nldiag-dev/CalculiX.exe
python test_NewLib/native_shells/run_out_of_plane_bending.py \
  --ccx build/nldiag-dev/CalculiX.exe --nx 16 --ny 4
```

## In-plane cantilever deflection

`run_in_plane_bending_cantilever.py` applies a zero-resultant axial-force
distribution at the free end, forming an in-plane couple about the shell
normal, and compares centreline lateral tip displacement with beam theory
using `I=thickness*width^3/12`. It also checks that clamp force reactions
balance the applied couple's zero net force. At 8-by-2, S4 passes with 0.64%
tip-deflection error; US3 has 44.0% error, and US45 has 15.4% error plus a large
clamp-force imbalance. Refining gives these US3 errors: 17.6% (16-by-4), 5.51%
(32-by-8), 1.70% (64-by-16), and 0.66% (128-by-32). S4 errors are 0.46% at
16-by-4 and 0.36% at 32-by-8. US45's tip error falls to 4.65% at 16-by-4, but
its clamp-force imbalance remains large, so it still fails overall. US3 does
converge to the beam reference, but needs far more elements than S4 for
comparable tip-deflection error in this case.

```bash
python test_NewLib/native_shells/run_in_plane_bending_cantilever.py \
  --ccx build/nldiag-dev/CalculiX.exe
python test_NewLib/native_shells/run_in_plane_bending_cantilever.py \
  --ccx build/nldiag-dev/CalculiX.exe --nx 16 --ny 4
python test_NewLib/native_shells/run_in_plane_bending_cantilever.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements US3 --nx 32 --ny 8
python test_NewLib/native_shells/run_in_plane_bending_cantilever.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements US3 --nx 64 --ny 16
python test_NewLib/native_shells/run_in_plane_bending_cantilever.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements US3 --nx 128 --ny 32
```

## Shared-node membrane patch

`run_multielement_membrane_patch.py` checks a two-element-wide constant-strain
patch for US3 (four triangles), US45 (two quadrilaterals), and S4 (two
quadrilaterals). It checks all six nodal reaction vectors against the
analytical plane-stress result, including zero net reaction at the shared
interior nodes. This exercises element assembly across shared nodes.

```bash
python test_NewLib/native_shells/run_multielement_membrane_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

US3 and S4 pass. US45 currently fails the analytical reaction check (maximum
nodal component error about 282.6 for this case); solver completion alone is
not counted as a pass. This is a known formulation failure, not an expected
success hidden by the runner.

## Aspect-ratio and unit-invariance probes

`run_aspect_ratio_sweep.py` repeats the analytical constant-strain patch at
element aspect ratios 1, 2, and 4 and checks nodal reactions against the
analytical solution. US3 and S4 pass; US45 fails, with maximum reaction error
about 457.1 over the sweep.

`run_unit_invariance.py` runs equivalent millimetre/MPa and metre/Pa versions
of the same patch. It compares converted nodal translations and forces (not
stress or rotational output). US3 and S4 pass; US45 fails the conversion check,
with a maximum response mismatch about 29,116.2. These failures are reported
rather than treated as acceptable solver completion.

```bash
python test_NewLib/native_shells/run_aspect_ratio_sweep.py --ccx build/nldiag-dev/CalculiX.exe
python test_NewLib/native_shells/run_unit_invariance.py --ccx build/nldiag-dev/CalculiX.exe
```

## Pure in-plane bending patch

`run_inplane_bending_patch.py` prescribes the polynomial axial displacement
`u(x)=kappa/2*(x-L/2)^2`, with the other membrane displacement fixed to zero.
The resulting piecewise-constant element strains approximate a linear
in-plane bending stress field with zero net axial force and nonzero bending
moment. The runner assembles the analytical element stress resultants and
checks the nodal reaction distribution.

```bash
python test_NewLib/native_shells/run_inplane_bending_patch.py --ccx build/nldiag-dev/CalculiX.exe
```

The runner accepts `--nx` and `--ny` to refine the strip mesh and applies a
scale-aware relative reaction tolerance of 0.05%. US3 passes on a 2-by-1
rectangle mesh (4 triangles); a 1-by-1 rectangle (2 triangles) cannot represent
the symmetric quadratic displacement field because both end displacements
match, producing zero bending strain. On the default 4-by-1 mesh, US45 fails
with a maximum nodal-force error of about 42.38, and S4 has a relative error of
about 1.92%. S4 error decreases with refinement: about
0.76% on 8-by-2, 0.35% on 16-by-4, 0.17% on 32-by-8, and 0.084% on 64-by-16.
The 128-by-32 S4 mesh passes at about 0.042% relative error. This convergence
trend suggests the earlier fixed absolute tolerance was too strict for fine
meshes; the coarse S4 patch still does not meet the scale-aware tolerance.

```bash
python test_NewLib/native_shells/run_inplane_bending_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements S4 --nx 8 --ny 2
python test_NewLib/native_shells/run_inplane_bending_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements S4 --nx 16 --ny 4
python test_NewLib/native_shells/run_inplane_bending_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements S4 --nx 32 --ny 8
python test_NewLib/native_shells/run_inplane_bending_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements S4 --nx 64 --ny 16
python test_NewLib/native_shells/run_inplane_bending_patch.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements S4 --nx 128 --ny 32
```

## US45 status

Equivalent US45 transverse, rotational, membrane-patch, infinitesimal
out-of-plane rigid-motion, and in-plane rigid-rotation decks are included as
focused probes. Run them with:

```bash
python test_NewLib/native_shells/run_us45_smoke.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

All five probes complete on `build/nldiag-dev/CalculiX.exe`. The earlier heap
corruption was caused by the probe decks declaring four integration points
while US45 writes results at twelve locations (four in-plane points times
three through-thickness points). The smoke runner currently checks completion
and nonempty `.dat` output; the US45 displacement/reaction responses still need
analytical assertions before these are considered mechanics acceptance tests.
