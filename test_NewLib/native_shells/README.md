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

## Solid and native-shell rigid bodies

`run_rigid_body_test.py` checks `*RIGID BODY` using C3D8 solids and native
MITC S3/S4 shells. It exercises NSET, explicit ELSET, generated ELSET, and
both REF NODE and ROT NODE controls in linear and NLGEOM static analyses.
It compares displacements with the analytical first-order or Rodrigues
rigid motion, checks all three shell rotation components and near-zero
stress, verifies six-DOF reference storage in solid-only models, and checks
that expanded-shell members are rejected. Loaded-neighbor cases compare the
NSET and ELSET responses and require nonzero flexible deformation, detecting
extra constrained nodes from connectivity overreads. Linear-to-NLGEOM step
transitions are exercised for each element type. Solid material-iteration
probes verify that NLGEOM-off kinematics remain first-order even when the
nonlinear solver is used. No third-party Python
packages are required; the runner reads the native VTU arrays directly.

```bash
python test_NewLib/native_shells/run_rigid_body_test.py \
  --ccx C:/path/to/CalculiX.exe --work-dir C:/path/to/new-results
```

The default enables nonlinear JSONL recording. For a build without nonlinear
diagnostics support, pass `--diagnostics unavailable`; the limitation is printed
and retained in `validation.json`. Such a run checks kinematics and stress,
not diagnostic instrumentation. `--diagnostics off` explicitly tests disabled
recording in a diagnostics-capable build. Each case retains its deck and logs;
its native PVD/VTU files are kept together in `visualizations/`. The report also
records the explicit executable path and SHA-256.

## Linear UBUSH user element

The focused `run_ubush_test.py` regression checks a two-node linear six-DOF
bushing. Define it with
`*USER ELEMENT,TYPE=UBUSH,NODES=2,INTEGRATIONPOINTS=1,MAXDOF=6`, then provide
six diagonal stiffnesses (`kx,ky,kz,krx,kry,krz`) through
`*USER SECTION,...,CONSTANTS=6`. A material is not required. An optional named
`*ORIENTATION` can be referenced by the user section; it defines the initial
translational and rotational stiffness axes. In geometrically linear steps,
initially noncoincident nodes are supported using the zero-state tangent of
the NLGEOM energy, including offset-induced translation-rotation coupling.
With `NLGEOM`, UBUSH uses an objective energy based on the node-1 corotating
frame and the principal logarithm of the relative nodal rotation;
noncoincident nodes are supported. The NLGEOM tangent and the noncoincident
linear initial tangent are currently computed by finite differences of that
energy. Coupled stiffness, nonlinear curves, damping, and hysteresis remain
unimplemented.

```bash
python test_NewLib/native_shells/run_ubush_test.py \
  --ccx build/cherry-pick-validation/CalculiX.exe
```

Run them with an explicit CalculiX executable path:

```bash
python test_NewLib/native_shells/run_us3_tests.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

The runner executes each deck in a temporary working directory and checks
printed displacements, analytical patch reactions, and near-zero reactions for
the rigid-motion probes. Gravity and centrifugal probes verify that the
consistent body loads produce nonzero displacement in the expected direction.
Perturbation-frequency probes check centrifugal preload assembly and verify
that a tensile static preload raises the US3 eigenfrequency through the
initial-stress geometric stiffness.
The rotating steady-state probe compares the complex displacement with and
without the centrifugal rotation marker, verifying that the Coriolis matrix
changes the US3 response.
The two-coordinate whirl-split probe compares the *COMPLEX FREQUENCY,CORIOLIS*
branches against the analytical forward/backward frequencies
`sqrt(omega0**2 + spin**2) +/- spin`.

### Analytical US3 whirl-split model

`us3_coriolis_whirl_split.inp` uses a single right-triangle US3 shell with
nodes at `(0,0,0)`, `(1,0,0)`, and `(0,1,0)`. Nodes 1 and 3 are fixed. At node
2, U1 and U2 are the lateral coordinates; an equal `SPRING1` support of
`k=1000` acts in each direction. U3 is also left active, but a `1e6` spring
places that out-of-plane mode well above the lateral pair. U4-U6 are fixed at
all three nodes.

The shell is the distributed mass and the source of the Coriolis matrix. Its
properties are `rho=1`, `h=1`, and `E=1e-4`; the low modulus makes the shell's
own lateral elastic stiffness negligible compared with the springs. For a
triangle of area `A=0.5`, the consistent US3 translational mass associated with
node 2 in either lateral direction is

```text
m = rho * h * A / 6 = 1/12
```

Thus the intended reduced lateral system is approximately isotropic:
`M=m*I`, `K=k*I`. With spin `Omega=20 rad/time` about global Z, its homogeneous
equations are

```text
m*q_ddot + 2*m*Omega*J*q_dot + k*q = 0
J = [[ 0, -1],
     [ 1,  0]]
```

Assume a harmonic whirl `q=q0*exp(i*omega*t)`. The determinant of the dynamic
stiffness is

```text
(k - m*omega^2)^2 - (2*m*Omega*omega)^2 = 0
```

Factoring gives the two positive angular frequencies

```text
omega_minus = sqrt(omega0^2 + Omega^2) - Omega
omega_plus  = sqrt(omega0^2 + Omega^2) + Omega
omega0      = sqrt(k/m)
```

For this case, `omega0=sqrt(12000)=109.5445 rad/time`, so the predicted whirl
branches are approximately `91.35529` and `131.35529 rad/time` (about `14.53965`
and `20.90585 cycles/time`). CalculiX reports `91.35528` and `131.3553
rad/time`; the runner checks both against the analytical values with a relative
tolerance of `2e-4`. The small residual US3 elastic stiffness accounts for the
tiny difference. The springs are therefore test supports that create a known
isotropic lateral stiffness, not a detailed shaft or bearing model.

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
as a pass. The extra US3 mode is not drilling: it has zero translations and
zero `R3`; it consists only of rotations about the two in-plane axes (`R1,R2`). On the
equilateral triangle its normalized pattern, up to sign, is `(0.866,0.5)` at
node 1, `(-0.866,0.5)` at node 2, and `(0,-1)` at node 3.
Tracing the source operators shows that both `us3_Bb` and `us3_Bs` annihilate
this mode, including every cell contribution to the smoothed shear. Their
rotational null intersection persists for right, scalene, and high-aspect-ratio
triangles, so it is not an equilateral symmetry artifact. The transverse
subsystem has nine nodal DOFs (`w,R1,R2`) but only three bending and two
smoothed-shear strain rows. Its four-dimensional nullspace contains the three
physical rigid modes plus the extra mechanism. This is hourglass-like broadly,
but it is not the classical reduced-integration hourglass mechanism; the
evidence points to underconstraint in the assumed bending/shear kinematics.
Do not add an ad hoc penalty without checking rigid-mode preservation, patch
consistency, and mesh-orientation/convergence behavior.

## Experimental US3 null-mode penalty

An experimental, dimensionless rank-one penalty can be selected as the second
US3 user-section constant: `*USER SECTION,...,CONSTANTS=2` followed by
`thickness,penalty_factor`. Existing one-constant US3 sections are padded with
a zero factor and retain the unstabilized behavior. For each triangle, the
penalty is projected onto the null vector of the combined bending/shear
rotation operator and scaled by `trace(Db)*area/max_edge_length^2`. This is a
diagnostic candidate, not an accepted production formulation.

The focused runners accept `--penalty`:

```bash
python test_NewLib/native_shells/run_stiffness_mode_check.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements US3 --penalty 0.001
python test_NewLib/native_shells/run_us3_tests.py \
  --ccx build/nldiag-dev/CalculiX.exe --penalty 0.001
python test_NewLib/native_shells/run_out_of_plane_bending.py \
  --ccx build/nldiag-dev/CalculiX.exe --elements US3 --penalty 0.001
python test_NewLib/native_shells/run_mesh_orientation_sweep.py \
  --ccx build/nldiag-dev/CalculiX.exe --penalty 0.001
python test_NewLib/native_shells/run_null_mode_frequency.py \
  --ccx build/nldiag-dev/CalculiX.exe --penalty 0.001
```

Initial factor sweep (`0`, `1e-4`, `1e-3`, `1e-2`, `0.1`, `1`, `10`) shows the
extra mode lifted at every positive factor while the six rigid modes remain
near-zero. At 8x2, transverse tip error changes from 2.557% at zero penalty to
2.572% at `1e-3`, 3.967% at `0.1`, 13.962% at `1`, and 43.845% at `10`. At
`1e-3`, orientation spread is 0.668% at 8x2 and 0.0382% at 16x4, close to the
unstabilized values of 0.668% and 0.0380%. These are initial screening results;
they do not yet establish a suitable penalty or replace the full patch,
aspect-ratio, unit-invariance, and convergence acceptance checks.

`run_null_mode_frequency.py` constrains a single equilateral US3 triangle to
the measured R1/R2 mode (plus one decoupled transverse coordinate), requests
the lowest frequency, and checks its modal shape before identifying it as the
penalty mode. For side length `L`, its predicted frequency is

`f = sqrt(12*penalty*E*(2+(1-nu)/2)/(rho*(1-nu^2))) / (2*pi*L)`.

The thickness cancels because both penalty stiffness and rotary inertia scale
with `h^3`. With `E=210000`, `rho=7.8e-9`, `nu=0.3`, `h=0.1`, `L=1`, and
penalty `1e-3`, CalculiX gives 145373.9 cycles/time, matching the projected
frequency within `2.5e-7` relative error. Tests confirm the expected scaling:
frequency varies as `sqrt(penalty)`, `sqrt(E)`, `1/sqrt(rho)`, and `1/L`, and is
unchanged when thickness doubles. At penalty `0.1`, the first mode switches to
a transverse-translation mode (1.322e6 cycles/time); the runner detects that
its shape is not the penalty mode, whose projected frequency is 1.454e6. Thus
the full eigenspectrum and mode shapes—not just the first reported frequency—
must be checked when setting a modal penalty.

`run_patch_modal_penalty.py` compares the first 12 modes of a clamped 2x2
transverse US3 patch (600x600 overall, 300 mm square cells) at zero and
nonzero penalty, including modal assurance (MAC) against the zero-penalty
shapes. With penalty `1e-3`, the largest frequency change among the first 12
modes is about 0.0065%, with same-index MACs essentially 1. At `0.1`, the
first-mode shift is 0.52%; at `1`, it is 5.03%. There is no extra near-zero
patch mode in this constrained assembled model: shared-node compatibility
already removes the isolated-element mechanism, so the single-element 485 Hz
estimate does not appear as a distinct patch eigenfrequency here. This is an
initial patch result, not a general guarantee for other connectivities,
boundary conditions, or larger meshes.

`run_free_patch_modal.py` checks the same US3 mesh with **all six DOFs free**.
For both zero penalty and `1e-3`, a nine-mode extraction completes and reports
six near-zero rigid-body modes followed by elastic modes at 95.34394, 160.18,
and 218.65 cycles/time (the latter two vary slightly with penalty). No seventh
near-zero mechanism appears. This is the first fully free six-DOF result; it
shows that the model can solve when the request is limited to the first nine
modes.

There is still a solver limitation to investigate: requests for 10–15 modes
have intermittently exited with Windows process errors even though the
frequency table was partly or fully written. The same 15-mode free-patch test
completes with standard S4, and the US3 case completes when all R3 DOFs are
constrained. This points to a US3/free-eigensystem interaction, but does not
yet identify the cause. The zero-mass/zero-stiffness drilling DOF is a
candidate; the evidence so far does not prove it. Use the nine-mode runner to
reproduce the currently reliable free-shell result:

```bash
python test_NewLib/native_shells/run_free_patch_modal.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

```bash
python test_NewLib/native_shells/run_patch_modal_penalty.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

`run_mesh_orientation_sweep.py` measures this effect in the relevant transverse
`w/R1/R2` response. It keeps the out-of-plane cantilever, clamp, and end moment
fixed, and compares uniform `bl-tr`, uniform `br-tl`, and checkerboard triangle
diagonal patterns. At 8x2, the spread in centreline tip deflection is 0.668% of
the beam reference; at 16x4 it falls to 0.0380%. This is the unstabilized
orientation-sensitivity baseline for later penalty-stiffness comparisons.

```bash
python test_NewLib/native_shells/run_mesh_orientation_sweep.py \
  --ccx build/nldiag-dev/CalculiX.exe
python test_NewLib/native_shells/run_mesh_orientation_sweep.py \
  --ccx build/nldiag-dev/CalculiX.exe --nx 16 --ny 4
```

## US3 isotropic J2 thickness tangent

`run_us3_j2_point_counts.py --ccx <solver>` runs the full homogeneous J2
uniaxial patch at 3, 4, 5, 7, 9, and 20 thickness points. It checks full-load
completion, the final integration-point indices, and every point's PEEQ
against `(E*strain - yield_stress)/(E + hardening_slope)`. This covers the
production stress-correction array, which previously remained sized for
three points and overran when the count increased. The helper-only tangent
test does not exercise that array. This patch requests FRD stress output,
but does not establish accuracy of surface extrapolation in plastic bending.

`run_us3_j2_tangent_check.py` compiles the production J2 return-map routines
and `us3_j2_shell_terms` helper into a small standalone finite-difference
driver. It checks the shell material force correction against its tangent for
elastic, uniformly plastic, and asymmetric through-thickness plastic states.
The asymmetric case is important: it catches thickness-coordinate/sign and
membrane–bending coupling errors that a uniaxial membrane patch cannot expose.
The driver checks all 18 local DOF columns, tangent symmetry, and several
thickness-point states; it uses synthetic Bm/Bb operators to isolate the
production integration helper from global element/corotational effects.
It also checks an ideal-plastic pure-bending section at `kappa=2*kappa_y`,
where the continuum rectangular section has half its depth plastic. For a
unit-width section, the continuum moment is `11/48*sigma_y*h^2 = 1.375*M_y`.
With US3's three thickness points, the two outer points are yielded and the
middle point is at zero strain; Simpson integration gives `M_y`. The test
checks the three-point result against this discrete expectation and reports
the continuum value so the quadrature limitation is visible rather than
mistaken for a constitutive/tangent failure.

Run with a Fortran compiler:

```bash
python test_NewLib/native_shells/run_us3_j2_tangent_check.py --fc gfortran
```

This is a local material/assembly check, not validation of the full
corotational US3 tangent, global pressure loading, or committed state across
rejected Newton iterations. Pair it with `run_us3_tests.py` for the elastic
shell probes when validating solver changes. The J2 uniaxial patch used during
development is not yet a checked-in deck; promoting it is a separate follow-up.

An exploratory full US3 cantilever strip with a tip-edge load corresponding to
`1.375*P_y` (the continuum half-depth-plastic section state) is kept under
`work/cases/us3_j2_ideal_plastic_cantilever_half_section/`. It reached accepted
load fraction 0.879177 (about `1.209*P_y`) and then cut back without converging
to the requested load. This is not a CI test and does not isolate the cause:
the result combines three-point thickness integration, the triangular shell
mesh, geometric response, and global Newton equilibrium.

## Finite-angle and nonlinear tangent status

The infinitesimal rigid-motion probes above do not establish finite-angle
objectivity. The US3 prescribed-motion regression
`run_us3_finite_rigid_rotation.py` now passes a 60-degree arbitrary-axis rigid
rotation with `NLGEOM=YES`; the maximum reaction in the current run was
`7.08e-13`. This verifies that rigid-rotation case only, not the general
nonlinear tangent or loaded nonlinear shell behavior. US45's previous
`no second order calculation for this type of element` failure remains
unchanged.

An exploratory imperfect-column post-buckling run using US3, relaxation factor
1.0, and `IR=12, IC=30, IL=20` reached the end of the step (105 increments).
One non-finite convergence measure triggered a cutback at increment 76; the
remainder completed and the final `.dat` and `.frd` contained no NaNs. The input
and outputs are local artifacts under `work/cases/`, not a checked-in regression
case. This is evidence of solver completion for that model, not general
post-buckling validation.

US3 has also been added to the `*DLOAD` shell load-label routing in `dloads.f`.
A small local pressure-membrane smoke case reached increment 31 but exhausted
cutbacks at increment 32. The load-routing change builds, but pressure response
and convergence are not yet validated; this result must not be presented as a
passing pressure benchmark.

## Local nonlinear large-displacement probes

Additional exploratory generators and results currently live under the ignored
`work/scripts/` and `work/cases/` directories; they are not checked-in regression
tests. Their status is:

- **Imperfect column post-buckling** (`run_column_buckling.py`): the US3
  q-initialization-fix baseline completed 102 increments in 102 attempts and
  299 Newton iterations. Center U3 was 2.792887 mm; the first buckling factor
  was 8.216174. These match the prior iteration/response baseline for this case.
- **Imperfect square-plate post-buckling** (`run_us3_postbuckling.py`): the
  q-initialization-fix US3 run with `1e-3` stabilization completed 102
  increments in 225 Newton iterations; center U3 was 7.800187 mm. This is four
  fewer iterations than the prior baseline with the same final center response.
- **Large-deflection cantilever elastica** (`run_us3_elastica_cantilever.py`):
  this uses a fixed-direction dead load, not follower pressure. At 24-by-4, the
  q-initialization-fix US3 run completed 20 increments in 116 Newton iterations
  (tip U1=-3.07749 mm, U3=-9.658617 mm); matching S6 previously completed in 76
  iterations (U1=-3.094055 mm, U3=-9.671852 mm). The US3 response is close to
  the prior run, but its corrected convergence metric yields a different
  iteration count. Detailed timing and artifacts are in
  `work/cases/us3_qfix_nonlinear_performance_baseline.md`.
- **True-pressure circular membrane** (`run_true_pressure_membrane.py`): the
  q-initialization-fix US3 12-by-48 run (`q=1e-3`) still did not converge: it
  reached 7 increments, 17 attempts, and 200 Newton iterations before exhausting
  cutbacks. Its last partial center U3 was 0.2443345 mm, not an equilibrium
  response. This is essentially unchanged from the earlier 198-iteration
  failure. A separate experimental, pressure-gated corotational tangent then
  completed this case in 54 increments and 125 iterations, with center U3
  3.263772 mm, in three identical repeats. Applying the same tangent to all
  NLGEOM elements instead caused the elastica to fail; the pressure gate is a
  diagnostic candidate only, not an accepted general formulation. Details and
  elastica controls are in `work/cases/us3_corot_tangent_experiment_summary.md`.

For these branch-specific runs, nonlinear JSONL diagnostics were requested
where applicable but this branch-specific solver build reported the cards as
unrecognized and produced no JSONL. The counts above are `.cvg` iteration
baselines only, not diagnostic records. Historical results remain under
`work/cases/us3_head_968b826_*`; refreshed runs and single-run timing records
are under `work/cases/us3_qfix_baseline_*` and summarized in
`work/cases/us3_qfix_nonlinear_performance_baseline.md`.

These local probes are useful for later tangent/convergence experiments, but
their results must remain distinct from checked-in regression coverage and
from validated physical predictions.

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

## Shell formulation keywords

## MITC3+ kernel prototype

`run_mitc3p_kernel_tests.py` compiles the standalone MITC3+ helpers and checks
the published cubic bubble interpolation and assumed-shear field, the 20-DOF
stiffness and bubble condensation, six rigid-body modes, recovery, offset
transforms, and the mass, initial-stress, and Coriolis operators. The solver
regression below exercises ordinary modal, prestressed modal, linear buckling,
and Coriolis whirl-splitting paths. MITC3+ remains limited to linear elastic,
small-displacement use; the drilling policy and broader shell compatibility
remain under qualification.

```bash
python test_NewLib/native_shells/run_mitc3p_kernel_tests.py
```

This also builds `mitc3p_metric_probe.f90`: the prepared StVK metric response
is compared with the retained quadrature operators for energy, forces, and
material/full/bubble tangents. The probe checks both bubble seeds, force-only
recovery, iteration-limit failure/retry, concurrent evaluation, and timer
neutrality. Preparation is local to an element invocation and changes neither
the integration rule nor the existing state ownership.

To check that small-load `NLGEOM` results reproduce the linear S3/S4 results for
slender, short and thin cantilevers in both millimetres and metres, run:

```bash
python test_NewLib/native_shells/run_native_linear_limit_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check native-shell `*EL PRINT` output, S4 shear stress, `OFFSET` with `NLGEOM`
and S4 convergence at large deflection, run:

```bash
python test_NewLib/native_shells/run_native_shell_output_test.py   --ccx build/mitc3p/CalculiX.exe
```

`*EL PRINT` supports `S`, `E`, `ME` and `COORD` for native S3/S4. Each in-plane
point (3 for S3, 4 for S4) is printed for the bottom and then the top surface,
in global axes. Transverse shear is the constant first-order value including
the 5/6 factor. Other element variables give a warning and are not printed.

To check S3 and S4 on warped shells against published twisted-beam and hemisphere
solutions, linear and with `NLGEOM` (about one minute), run:

```bash
python test_NewLib/native_shells/run_native_warped_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check a single orthotropic ply with `*ORIENTATION` on S3 and S4 against textbook
solutions and the expanded S8R element, run:

```bash
python test_NewLib/native_shells/run_native_lamina_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check `*SHELL SECTION, COMPOSITE` on S3 and S4 against laminate theory, a sandwich
solid mesh and S8R, and the ParaView files of `*EL VTU`, run:

```bash
python test_NewLib/native_shells/run_native_laminate_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check `*EL VTU` for solids against the `.frd` file, run:

```bash
python test_NewLib/native_shells/run_el_vtu_solid_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check the contact results `CSTR` and `CDIS` of `*EL VTU` against the `CONTACT`
block of the `.frd` file, run the test below. `--reference <older executable>`
also compares the bytes of files with only `S`; it must be built with the same
compiler options.

```bash
python test_NewLib/native_shells/run_el_vtu_contact_test.py   --ccx build/enhanced-dev/ccxe.exe
```

`run_el_vtu_part_test.py` (same `--ccx`) checks the part numbers of the label `PART`.

`run_rigidbody_vtu_test.py` checks that rigid-body MPCs produce line cells from
the reference node to selected dependent nodes, and that endpoint displacement
values—including the reference-node `U`—are present in the VTU point data.

### Automatic shell thickness in VTU

Every `*EL VTU` file automatically includes scalar PointData `THICKNESS`,
independent of the requested S/E/UR fields. It is the total **reference**
thickness in model length units, summed over laminate plies. Nodal taper
is retained and element-local duplicate points preserve section jumps at
shared nodes. Native S3/S4 and expanded shells/membranes are supported;
expanded bottom/top/midside points map to their original midsurface node.
Offsets and modal/deformed coordinates do not change the reference value.

True solids, plane-stress/strain solids, beams, UBUSH endpoints and
rigid-body spider-only points receive NaN, not zero. No new deck request
is needed: select `THICKNESS` from Point Data in ParaView.

```bash
python test_NewLib/native_shells/run_el_vtu_thickness_test.py \
  --ccx C:/path/to/CalculiX.exe --work-dir C:/path/to/new-results
```

This checks constant and tapered native/expanded shells, laminates,
section jumps, modal/buckling and time-series frames, mixed shell/solid/
connector/spider models, and ELSET-filtered exports. The rigid-body runner
also checks that reference thickness is present and unchanged in its
linear, nonlinear and step-transition outputs.

### Stress-based utilization ratios

Native S3/S4 shell materials can use `*FAIL STRESS,CRITERION=VONMISES`
(alias `MISES`) followed by one positive allowable stress. The utilization
is `sigma_VM / allowable`, including both transverse shear components with
the shell's thickness-normal stress set to zero. `UR=1` reaches the allowable;
this is an output check, not a plasticity/damage model or an element-deletion
criterion. Supply a linear-elastic material; it can be isotropic or orthotropic.

```text
*FAIL STRESS,CRITERION=VONMISES
355.
```

Request `UR` using `*EL PRINT` or `*EL VTU`, `URALL` using `*EL PRINT`, and
`URMAX` using `*EL VTU`. VTU arrays are cell data: `UR_PLY001` etc. contain
the element/ply envelope maximum over the bottom/top section points;
`URMAX`, `URMAX_PLY`, `URMAX_MODE` and `URMAX_CRITERION` identify the worst
ply and governing criterion. Homogeneous isotropic shells are supported as
one ply. The shared `FIBRE` and `INTERFIBRE` components duplicate the Von
Mises ratio; they do not imply composite failure modes. Mode 21 is
`VON_MISES`. Missing strengths produce NaN, not zero utilization. Solids and
UBUSH have no UR.

The Von Mises regression checks tension, compression, equal biaxial stress,
shear, mixed stress and reversal, zero stress, axes invariance, load scaling,
VTU-only output, mixed Puck/Von Mises laminates with transverse shear, missing
strengths, restart persistence and invalid input:

```bash
python test_NewLib/native_shells/run_native_mises_test.py \
  --ccx C:/path/to/CalculiX.exe --work-dir C:/path/to/new-results
```

For material-axis **Max Strain**, use the same output labels and supply
five or seven dimensionless limits:

```text
*FAIL STRESS,CRITERION=MAXSTRAIN
0.015,0.012,0.005,0.008,0.02,0.03,0.03
```

The order is `epsilon1_t, epsilon1_c, epsilon2_t, epsilon2_c, gamma12`,
optionally followed by **both** `gamma13, gamma23`. Every supplied magnitude
must be finite and positive; compressive normal limits may also be signed
negative. Five values explicitly define an in-plane-only check. No transverse
allowables are inferred, and thickness-normal strain is not checked.

The criterion uses recovered ply strains in reference material axes. Tensor
shear is doubled to compare `gamma_ij=2*E_ij` with the supplied engineering-shear
limits. In NLGEOM these are Green--Lagrange components, not logarithmic strains
or finite shear angles. `FIBRE` reports the direction-1 ratio, `INTERFIBRE`
the worst direction-2/shear ratio, and `UR` the overall maximum. Modes 31--37
are `MAX_E1_T`, `MAX_E1_C`, `MAX_E2_T`, `MAX_E2_C`, `MAX_G12`, `MAX_G13`,
`MAX_G23`. The example values are illustrative, not material recommendations.

```bash
python test_NewLib/native_shells/run_native_maxstrain_test.py \
  --ccx C:/path/to/CalculiX.exe --work-dir C:/path/to/new-results
```

This checks all modes, tensor/engineering shear conversion, material-axis
rotation, five/seven-limit behavior, UR-only requests, mixed Puck/Von Mises/
Max Strain plies, restart, input errors, and finite extension with a superposed
rigid rotation. Nonlinear recording is enabled by default; for a build without
diagnostic support, pass `--diagnostics unavailable` and retain that limitation
in the report. Max Strain is an output criterion, not a constitutive model.

### Multiple criteria on one ply

Several `*FAIL STRESS` cards may follow one `*MATERIAL` card. Each criterion
is evaluated independently on the same ply response; a criterion type may
occur only once per material (`MISES` and `VONMISES` are the same type).
Every criterion retains its own PLY response and mode. `UR` and `UR_PLYxxx`
report the maximum (envelope) over criteria for each ply, with all components
coming from the governing criterion. Exact ties select the lowest criterion
number (1 Puck, 2 Von Mises, 3 Max Strain); ties across plies select the
lowest ply.

* `*EL PRINT` with `UR` prints the envelope table as before. `URALL` prints
  one row per criterion per ply: `(elem, ply, criterion, UR, FIBRE,
  INTERFIBRE, MODE, name)`.
* `*EL VTU` with `UR` adds criterion-specific arrays such as
  `UR_PLY001_PUCK`, `UR_PLY001_VONMISES` and `UR_PLY001_MAXSTRAIN`, in
  addition to the `UR_PLY001` envelope. Plies whose material lacks a
  criterion contain NaN in that array; only criterion types present on the
  selected shell elements are exported.
* `*EL VTU` with `URMAX` adds `URMAX_CRITERION` (integer cell data, 0 when
  missing) and the `UR_CRITERIA` field-data legend mapping criterion numbers
  to names.

```text
*FAIL STRESS,CRITERION=PUCK,FIBER=CARBON
1600,1200,50,200,75
*FAIL STRESS,CRITERION=VONMISES
500
*FAIL STRESS,CRITERION=MAXSTRAIN
0.015,0.012,0.005,0.008,0.02,0.03,0.03
```

The multi-criterion regression checks every input order, all three criteria
on one ply, per-criterion winners, envelopes, text/VTU arrays and legends,
mixed laminate layers, per-element material scoping, nonlinear rotation,
restart persistence, zero ties, duplicate-criterion rejection, and `URALL`
without criteria:

```bash
python test_NewLib/native_shells/run_native_multi_criteria_test.py \
  --ccx C:/path/to/CalculiX.exe --work-dir C:/path/to/new-results
```

The default enables nonlinear JSONL recording; pass `--diagnostics unavailable`
for a build without diagnostic support.

To check the existing Puck criterion (`*FAIL STRESS`, `UR`, `URMAX`), run:

```bash
python test_NewLib/native_shells/run_native_puck_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check `OFFSET` on curved and tapered shells against nodes at mid-thickness, run:

```bash
python test_NewLib/native_shells/run_native_offset_test.py   --ccx build/mitc3p/CalculiX.exe
```

To check restarts (committed state, changed load, missing `.elstate` file), run:

```bash
python test_NewLib/native_shells/run_mitc3p_restart_test.py \
  --ccx build/mitc3p/CalculiX.exe
```

To check restarts of models with gaps in the element numbering (solids, beams,
expanded and native shells), run:

```bash
python test_NewLib/native_shells/run_restart_element_gaps_test.py \
  --ccx build/mitc3p/CalculiX.exe
```

Run the solver-level dynamics and stability checks with:

```bash
python test_NewLib/native_shells/run_mitc3p_dynamics_test.py \
  --ccx build/mitc3p/CalculiX.exe
```

The MITC3+ Coriolis check adapts the US3 single-triangle spring rotor to a
native S3 section. It compares both complex whirl frequencies against the
analytical `sqrt(omega_0^2 + Omega^2) +/- Omega` pair using the consistent
triangular nodal mass `rho * h * A / 6`.

`*SHELL SECTION` uses `FORM=` to select a formulation. `FORM=MITC4+` selects the native formulation for ordinary S4
elements. `FORM=MITC` selects native MITC4+ on ordinary S4 and native MITC3+
on ordinary S3; other topologies use the existing expanded route, with a
warning. `FORM=MITC4+` and `FORM=MITC3+` are strict and reject incompatible
topologies.
`FORM=MITC3+` is strict and requires ordinary S3. Its current capability limits
are summarized in `docs/MITC_SHELL_ARCHITECTURE.md`.

The focused regression checks `FORM=MITC4+` and `FORM=MITC` against the
analytical S4 patch, verifies that `FORM=MITC` selects native MITC3+ for an S3
and handles a mixed S3/S4 section, and checks that `FORM=MITC4+` rejects that
mixed section:

```bash
python test_NewLib/native_shells/run_mitc4p_native_s4_test.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

## Nodal-thickness tapered cantilever

`run_nodal_thickness_taper.py` checks native MITC3+ and MITC4+ using a
1000-by-100 mm cantilever whose thickness varies linearly from 20 mm at the
clamp to 10 mm at the tip. It applies a 1000 N tip load and self-weight. The
runner compares total weight (from the clamp reactions), centreline tip
deflection, and root outer-fibre stress with Euler-Bernoulli references using
the variable section inertia `I(x)=width*thickness(x)^3/12`. The default 20-by-4
mesh gives about 0.8% tip-displacement error and 7.7% (MITC3+) / 9.7% (MITC4+)
root-stress error. Summed `RF` under-reports weight by 3.3% because the manual
defines `RF` as reaction plus applied nodal load; at prescribed DOFs these
contributions cancel. This matches the root-edge tributary volume
`width*(length/nx)*root_thickness/2`; adding that analytically known share gives
0.03% weight error. Refinement from 10 to 40 lengthwise elements halves the raw
reaction shortfall each time, matching this boundary-share explanation. The
displacement/stress tolerances are an initial beam check, not a mesh-convergence
or general tapered-shell validation.

```bash
python test_NewLib/native_shells/run_nodal_thickness_taper.py \
  --ccx build/mitc3p/CalculiX.exe
```

## Native MITC4+ nonlinear equilibrium

```bash
python test_NewLib/native_shells/run_mitc4p_kernel_tests.py
python test_NewLib/native_shells/run_mitc4p_nonlinear_equilibrium_test.py \
  --ccx C:/path/to/CalculiX.exe
```

The kernel probe checks integrated force/tangent finite differences, the
physical transverse-shear linear limit, and the complete global tangent
including drilling and offset mapping on tilted/distorted elements.
It also checks an independent affine Green-Lagrange stress/strain solution
on a skew trapezoid (uniform thickness through both recovery entry points).
On a tilted trapezoid, all four cyclic orderings and their reversed-normal
counterparts must preserve energy, permuted global force/tangent and recovered
global stress/strain tensors, for constant and varying nodal thickness.
Recovery Gauss sites are matched by physical position and section faces are
swapped on normal reversal. This catches transposed reciprocal surface bases,
which axis-aligned and self-consistent force/tangent finite differences miss.
The solver regression checks force-controlled 10% uniform extension against
the analytical plane-stress StVK nominal traction with transverse contraction
suppressed, and identical response with diagnostics enabled and disabled.
It also runs a consistently oriented 20-quad circular thin plate to full
follower pressure with default solver controls, checks JSONL contexts against
CVG/STA, and balances pressure against support reaction. Printed shell RF
contains internal nodal forces; the test subtracts pressure applied directly
at constrained rim nodes to obtain net reaction. The coarse center-deflection
bound guards against missing geometric stiffening, not mesh-accuracy error.
Use `--work-dir` with a new directory to retain decks, logs, executable hash,
and results. No reference study files are changed.

These checks cover the corrected S4 nonlinear activation, external RHS
counting, additive rotation coordinates, recovery baseline, shear metric,
and drilling Hessian. They do not establish general nonlinear qualification;
older linear-only scope descriptions below predate these corrections.

## Native MITC4+ modal probe

`run_mitc4p_modal_test.py` exercises the supported native MITC4+ linear
frequency path on the same clamped 2-by-2 quadrilateral patch as expanded S4.
It checks that twelve native modes are positive, verifies six near-zero rigid
modes on free patches of both formulations, compares the first three elastic
frequencies on those free patches, and checks that doubling density scales the
first elastic frequency by `1/sqrt(2)`. It also verifies that all requested
native modes contain nodal displacement records in the FRD output. This
focused small-patch runner does not assert mode-shape correlation or mesh
refinement; those exploratory cantilever comparisons are kept in the workspace
validation record. The heavily constrained patch's higher frequencies differ
substantially between formulations, so those values are printed as diagnostics
rather than asserted equivalent.

```bash
python test_NewLib/native_shells/run_mitc4p_modal_test.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

Native MITC4+ modal assembly currently supports linear isotropic elastic
frequency analysis with uniform thickness and positive material density. It
does not add thermal, body-load, orientation, or nonlinear/prestressed modal
support.

## Linear buckling

`run_mitc4p_buckling_test.py` checks a 20-by-20 simply supported square S4
plate under uniaxial compression. It runs both native MITC4+ and the default
expanded S4 formulation, requests six factors, and checks the first factor
against the approximately 3.61 plate reference and against the expanded-S4
result. The current native result is 3.617038; expanded S4 gives 3.645400.
The runner is invoked with:

```bash
python test_NewLib/native_shells/run_mitc4p_buckling_test.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

The buckling path uses reference-step shell stresses at four in-plane Gauss
points on both thickness surfaces to form the MITC4+ initial-stress stiffness.
As with the current native static/modal path, thermal coupling, body loads,
material orientations, nonuniform thickness, and non-isotropic materials are
not supported. This regression establishes the flat-plate linear buckling
case; it does not validate nonlinear or post-buckling response.

`run_mitc4p_stress_coriolis_test.py` follows the US3 preload and analytical
whirl-split probes with native MITC4+. A tensile preload must raise the first
perturbation frequency, and a symmetric two-coordinate rotor must reproduce
the analytical Coriolis split. Run it with:

```bash
python test_NewLib/native_shells/run_mitc4p_stress_coriolis_test.py \
  --ccx build/nldiag-dev/CalculiX.exe
```

The probe checks the linear perturbation initial-stress stiffness and the
linear Coriolis matrix; it does not validate nonlinear shell response or
general rotating-shell load cases.

## Linear capability comparison: US3 and native MITC4+

The table records focused regression coverage, not certification of every
load, mesh, or material combination.

| Capability | US3 reference | Native MITC4+ |
| --- | --- | --- |
| Linear static response | Targeted displacement, membrane-patch, rigid-motion, gravity, and centrifugal probes pass in `run_us3_tests.py`. | Analytical static S4 patch passes in the native formulation regression. |
| Modal frequency | Baseline and centrifugal-perturbation frequency probes pass in `run_us3_tests.py`. | Modal patch, free rigid modes, and density scaling pass in `run_mitc4p_modal_test.py`. |
| Preload stress stiffening | Tensile preload raises the perturbation frequency in `run_us3_tests.py`. | Tensile-preload perturbation-frequency check passes in `run_mitc4p_stress_coriolis_test.py`. |
| Linear buckling | US3 plate and beam reference decks are available; the plate reference factor is 3.633148. | Six-mode plate regression passes; first factor 3.617038 in `run_mitc4p_buckling_test.py`. |
| Coriolis | Analytical complex-frequency whirl split and a rotating steady-state response comparison pass in `run_us3_tests.py`. | Analytical complex-frequency whirl split passes in `run_mitc4p_stress_coriolis_test.py`; broader rotating-shell cases and steady-state response are not yet validated. |
| General loads | Gravity and centrifugal probes pass. A local nonlinear uniform-pressure membrane smoke case completed all 50 increments; the corrected rim-reaction balance matched the integrated pressure resultant within 4.1e-8 relative error. The coarse 4x16 mesh center displacement was about 6% below the reference, so this is routing/equilibrium evidence, not mesh-accuracy validation. | General body and element loads are not implemented in the native element path; Coriolis uses a dedicated assembly path. |
| Shell offset / eccentric loading | No offset-aware kinematics are implemented. `*USER SECTION` does not provide an offset, and the US3 kernel uses the mesh nodal coordinates and section thickness directly. Do not rely on an offset to create eccentric force/moment coupling. | `OFFSET` is parsed by `*SHELL SECTION` but is not passed to the direct MITC4+ kernel, which has no eccentric kinematic mapping. Do not rely on it for offset-induced moments. |

The current native MITC4+ scope is ordinary four-node S4, isotropic linear
elastic material, and uniform thickness. Thermal coupling, orientations,
non-isotropic materials, nonuniform thickness, nonlinear geometry, and
post-buckling are not supported. US3 is a three-node user element and has a
broader material path (including isotropic rate-independent J2, without
kinematic hardening). These differences mean that US3 is a reference for
selected capabilities, not proof of equivalence between the formulations. The
US3 pressure result is a focused smoke test only: broader mesh-convergence and
pressure-response validation remain open.

For comparison, the legacy expanded shell route does account for offsets. At
shared nodes, differing offsets trigger CalculiX's knot construction; the
manual warns that this can make the connection too stiff. That legacy behavior
is not currently provided by either US3 or native MITC4+.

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
