# MITC Native Shell Architecture

## Purpose and status

This note records the architecture and implementation status for selectable
shell formulations based on the Mixed Interpolation of Tensorial Components
(MITC) in CalculiX's existing shell topologies:

| Existing topology | Current `FORM=MITC` behavior | MITC target/status |
| --- | --- | --- |
| Ordinary S4 (4-node quadrilateral) | Native MITC4+ | Implemented |
| Ordinary S3 (3-node triangle) | Native MITC3+ | Implemented for the documented linear and linear-perturbation paths; see the capability matrix below |
| S4R, S6, S8, and other unsupported shell topologies | Existing expanded route, with a warning | MITC6/MITC8 targets remain proposed; other topologies are not implemented |

### S4 nonlinear equilibrium corrections (December 2026)

The native S4 total-Lagrangian path is activated by its active nonlinear
element-state record, not by `ccx_results_get_nlgeom` (an output-only flag).
Recovery uses `ccx_element_state_get_nlgeom`, so Newton residual evaluation
and output evaluate the same nonlinear force. The active `resultsini` update
adds total rotation-vector coordinates; the tangent must not be remapped to
left-composed spatial increments.

`mafillsm` accumulates element `ff` into **external** force. Consequently the
linear-baseline-minus-nonlinear-force reconstruction is returned only for
force recovery (`rhsi=0`), not external RHS assembly (`rhsi=1`). Recovery's
linear baseline excludes initial-stress stiffness, matching assembly's
`kbase`. The nonlinear drilling force is differentiated with its energy
Hessian, rather than approximated by a constant linear/TL baseline difference.
Physical transverse shear uses the thickness dual factor `2/h` in both
constitutive response and stress/strain recovery. Nonlinear recovery returns
the CalculiX tensor order `xx,yy,zz,xy,xz,yz`, matching linear recovery;
the two transverse-shear slots had been interchanged.

The nonlinear constitutive/recovery maps use reciprocal surface tangents:
for `g_r=(rx,ry)` and `g_s=(sx,sy)`, these are
`g^r=(sy,-sx)/det` and `g^s=(-ry,rx)/det`. Using rows instead of columns of
the inverse surface metric transposes its off-diagonal entries and produces
incorrect strains on skew quads. The same correction applies to constant-
and nodal-thickness recovery. Kernel regressions check independent affine
Green-Lagrange stress/strain recovery and cyclic/reversed-node invariance of
energy, global force/tangent and global recovered tensors on a tilted
trapezoid, including varying nodal thickness. Reversed normals swap the
corresponding section faces; Gauss sites are matched by physical position.
This metric correction alone does not establish removal of coarse-mesh
deflection artifacts in the circular membrane study.

Validation covers the integrated force/tangent, global frame and offset maps
on tilted/distorted quads including drilling, transverse-shear linear-limit
scaling, a 10% extension analytical StVK force-controlled equilibrium, and
completion/equilibrium of a 20-element thin circular follower-pressure ramp.
Recording enabled/disabled gives identical extension displacements. These
checks do not qualify general finite-strain accuracy, mesh convergence,
nonlinear dynamics, or arbitrary shell/contact coupling.

The development circular comparison deck had opposite normals in its four
core quads and sixteen ring quads, hence opposite pressure directions. Keep
that loading issue separate from solver activation/RHS/tangent defects;
consistent orientation is required for a uniform-pressure benchmark. A huge
linear deflection is expected for its `h=0.1 mm`, `a=50 mm` plate and does not
by itself diagnose stiffness failure.

### Native MITC3+ compatibility matrix

This matrix describes the current `FORM=MITC3+` implementation, not general
CalculiX support for these procedures with other element formulations. “Not
supported” means the native element path rejects the request or lacks the
required matrix/load contribution; it must not be inferred from input parsing
alone.

| Capability | MITC3+ status | Scope / reason |
| --- | --- | --- |
| Linear static | Supported | Small-displacement linear elastic response; isotropic or orthotropic layers. |
| Stress and strain output | Supported | Native section recovery at three triangle points and two faces; nodal output includes the S3-specific averaging path. |
| Section offset | Supported, constrained | Offset is included in stiffness and recovery. The current kernel requires a planar triangle and uniform positive nodal thickness. |
| Nodal thickness | Partially supported | MITC3+ and MITC4+ solver paths use formulation-specific nodal thickness for linear stiffness, mass, initial-stress stiffness, offset mapping, Coriolis weighting, and linear stress recovery. The tapered-cantilever regression checks weight (with the omitted constrained-boundary DLOAD share added analytically), deflection, and root stress for both formulations. MITC4+ also uses nodal thickness in nonlinear integration and recovery. Nonuniform-thickness nonlinear MITC3+ remains explicitly rejected. |
| Ordinary modal / `*FREQUENCY` | Supported | Requires positive density; uses consistent translational and in-plane rotary inertia (no drilling rotary inertia). |
| Prestressed / stress-stiffened modal analysis | Supported | Initial-stress stiffness is included for linear perturbation analysis; nonlinear preload analysis is not supported. |
| Linear buckling / `*BUCKLE` | Supported | Linear initial-stress stiffness is returned for the buckling eigenproblem. |
| Coriolis / complex-frequency rotation | Supported | Coriolis operator is assembled for rotating complex-frequency analysis; validated with a two-coordinate whirl-splitting probe. |
| Perturbation geometric stiffness (`iperturb(1/2)`) | Supported | Initial-stress stiffness is added for both perturbation flags, matching the MITC4+ path; a small-load `NLGEOM=YES` regression exercises the second-order tangent. |
| Large-displacement / large-rotation response (`NLGEOM`) | Supported | Total-Lagrangian formulation with finite rotations and small strains. |
| Materially nonlinear response | Not supported | No nonlinear material update or persistent shell integration-point state is implemented. |
| `*DLOAD` / element distributed loads | Pressure | `P`, `P1` and `P2`, following the surface in `NLGEOM`. Edge loads are rejected. An element set may contain native and expanded shells: `P` acts along the normal and `P2` against it, on all of them. For expanded shells without native shells in the set the face number is ignored. |
| Body loads | Supported | `GRAV` and `CENTRIF` at the centre of mass of the section. |
| Thermal coupling | Not supported | Thermal coupling is explicitly rejected. |
| Material orientation / laminates | Supported | `*ELASTIC` isotropic, `TYPE=ORTHO` or `TYPE=ENGINEERING CONSTANTS` with an optional `*ORIENTATION`, one layer or `COMPOSITE`, linear and `NLGEOM`. Stress and strain per layer in material axes in the `.dat` file and with `*EL VTU`. `TYPE=ANISO` is not supported. The same holds for S4. |

The element capability boundaries are enforced in `src/e_c3d_mitc3p.f`;
complex-frequency Coriolis assembly also dispatches through `src/mafillcorio.f`.
Offset-aware stiffness, mass, initial-stress stiffness, Coriolis, and recovery
are implemented in `src/mitc3p_sub.f`. Solver-level coverage is provided by
`test_NewLib/native_shells/run_mitc3p_dynamics_test.py`.

`FORM=` is the sole formulation keyword; this functionality is not released,
so all in-repository decks and tools use the new spelling directly.

The exact published variants, interpolation rules, and conventions must be
identified and documented before their implementation is treated as settled.
In particular, “MITC4+” must name a specific formulation, not just a generic
enhancement of MITC4. This document proposes software boundaries; it is not a
derivation or a claim that the three elements share identical kinematics.

The formulation is selected per shell section and resolved per element
topology. Omission preserves the current
CalculiX formulation and behavior. The target shell interface is
six degrees of freedom per node, with the drilling-rotation treatment made
explicit for each formulation. Existing user elements such as US3/US45 remain
available; this work should not add new user-element labels for the MITC
formulations.

## Design principles

1. **Share stable mechanics and solver-facing services.** Common geometry,
   coordinate transforms, section/material integration, assembly conventions,
   mass handling, and result recovery should have one implementation where
   their mathematics and data contracts genuinely match.
2. **Keep assumed-strain kernels formulation-specific.** MITC4+, MITC6, and
   MITC8 have different interpolation spaces, tying points, and potentially
   different stabilization. Each must have an explicit kernel rather than
   being forced through one opaque generic strain routine.
3. **Separate element mathematics from CalculiX integration.** A thin topology
   adapter should translate CalculiX's element-call context plus the selected
   section formulation into the common shell contract and return forces,
   matrices, and state. Formulation parsing/dispatch, DOF activation, loads,
   output, and procedure support remain explicit integration responsibilities.
4. **Build and verify in stages.** Establish the small-displacement linear
   formulation and tests before adding finite-rotation mechanics. A linear
   MITC tangent is not automatically a consistent geometrically nonlinear
   tangent.
5. **Do not copy reference implementations.** Published formulations and
   external code may inform equations and test design, but source reuse
   requires a separate license and compatibility review.

## Proposed software layers

### 1. CalculiX formulation selection and topology adapters

The input parser associates a formulation identifier with each shell element
from its section using the `FORM` parameter. The
value `EXPANDED`
names the existing shell behavior and its continuum-expansion route. Omitting
the parameter selects the release's current default, which initially is the
existing expanded behavior. Existing element labels such as S4, S6, and S8 remain
the topology selectors; they must not be overloaded to imply a new formulation.
`EXPANDED` retains its defined behavior across releases. The omitted-option
default may change in a future release, but that change must be deliberate,
documented, and must not repurpose `EXPANDED`; users who need the expanded
behavior for result reproducibility can select it explicitly. New or revised
mechanics require a distinct formulation value rather than repurposing
`EXPANDED`. An explicitly selected non-expanded formulation selects a direct
pure-shell route by default; dispatch combines topology and formulation and
rejects incompatible or unsupported combinations
rather than silently falling back. `FORM=MITC` is topology-aware: ordinary S4
elements use native MITC4+, ordinary S3 elements use native MITC3+, and other
topologies use the existing expanded formulation with a warning. `FORM=MITC4+`
and `FORM=MITC3+` are strict and reject incompatible topologies.
Topology-specific adapters
map connectivity, section/material data, solution state, loads, and analysis
options to the common shell API.

The current dispatch in the element routines and existing US3/US45 paths are
useful integration references, not proof that a formulation switch can be
carried through all solver consumers. Equation numbering, active DOFs, section
parsing/storage, assembly, MPCs/ties, loads, mass/dynamics, buckling, contact,
and result recovery require a separate coverage audit.

The first S4 integration audit confirms that this is a solver-routing change,
not just a new element kernel. `shellsections.f` currently writes material,
orientation, thickness, and offset but has no per-element formulation storage;
`gen3delem.f` unconditionally sends S4 through `gen3dfrom2d`; and both the
Fortran assembly and C equation-numbering paths treat ordinary S4 as a
three-translation-DOF element. Six-DOF activation is currently keyed to
recognized user-element labels in `mastruct.c`, which is not an allowed route
for this feature. Therefore, the implementation needs an explicit internal
formulation channel from section assignment through expansion selection,
equation numbering, matrix/mass assembly, and output. It must not be encoded
by relabeling the input element as a user element. Before implementing the
MITC4+ kernel, define that channel and its lifetime/storage contract, and make
the default/`EXPANDED` branch demonstrably identical to the existing path.

### 2. Shared shell support

Candidate shared services include:

- reference and current element frames, local/global transformations, and
  geometry/Jacobian checks;
- shared constitutive-point services for material data, stress/tangent calls,
  state-variable transfer, and error handling, subject to a clearly defined
  strain/stress-measure contract;
- shared tensor conversion and assembly utilities only where the shell and
  solid measures genuinely coincide; the solid continuum deformation-gradient
  routines are references, not shell kinematics to call directly;
- common nodal translation/rotation conventions and section kinematic helpers;
- section-point and through-thickness quadrature management;
- material response and state-variable handling through CalculiX-supported
  interfaces;
- assembly of internal force, tangent, and mass from element contributions;
- common pressure/load transformations where the formulation permits them;
- common result/state packing and error/status reporting.

Sharing is conditional: geometry interpolation, rotations, or section response
must not be unified where the selected formulation requires a different
mathematical treatment.

The solid `NLGEOM` path is a useful integration reference, not a ready-made
shell evaluator. `resultsmech` forms the displacement gradient from the
reference-geometry shape derivatives, calls `calctotstrain` for Green--Lagrange
strain, delegates material response to `materialdata_me`/`mechmodel`, and
assembles internal force with both the stress-gradient term and its nonlinear
geometric contribution. This makes its broad solver contract reusable in
principle (material-point inputs/outputs, state handling, and force assembly
conventions), but its three-dimensional continuum strain interpolation does
not include shell directors, nodal rotations, MITC assumed shear, or bubble
rotations. Those remain in each formulation kernel.

For MITC3+, first establish an element-evaluation contract that supplies the
formulation-specific generalized strain and its variation at each section
point, and returns section stress/resultants plus a consistent material
tangent. The kernel then forms the total-Lagrangian internal force and
linearization, including geometric terms, and passes nodal force and tangent
through the existing CalculiX assembly interface. Do not equate the current
`vcur` plumbing with nonlinear support: it only makes nodal state available;
the current MITC3+ stress recovery and `K*u` force path remain linear.

The MITC3+ point kinematics prototype evaluates the paper's quadratic
incremental director change, covariant Green--Lagrange strain, and point strain
variation for three corner translations/rotations plus two bubble rotations.
It also reconstructs directors from CalculiX's total nodal rotation vectors
using `rotationvectorinv` and returns the derivative with respect to those
vectors. A separate total-current-state evaluator forms reference/current
covariant bases and total Green--Lagrange strain; its point B matrix is checked
against finite differences. The current-state wrapper also evaluates raw
nonlinear shear at the six published ties, applies the MITC3+ assumed-shear
field, and interpolates its strain variation consistently. Kernel probes cover
translation objectivity, a large rigid rotation, noncommuting rotation
composition, and rotational derivatives.
The isolated point material helper currently supplies a plane-stress
St. Venant--Kirchhoff energy, internal-force contribution, and material tangent;
it transforms covariant strains through the reference metric before applying
the material law, and its energy gradient is checked by finite differences. A
separate prototype integrates this material response with the seven-point
triangle rule and three thickness points; a rigid-rotation test gives zero
energy and force. Neither prototype is the CalculiX material/state interface.
The probe also finite-differences all columns of the assumed-shear B matrix at
a deformed state. An analytical strain Hessian propagates the director-map
Hessian through the covariant basis and six tying points; its columns match
centered differences of B. Contracting that Hessian with point stress gives a
geometric tangent, and the material-plus-geometric point tangent matches the
finite-difference force Hessian. The seven-point/three-point integration path
also integrates material and geometric terms; its full tangent matches
centered finite differences of integrated internal force at a deformed state.
That prototype covers only the 18 physical corner DOFs; the separate
20-DOF bubble integration described below is not yet checked against force
finite differences or statically condensed.

For eventual nonlinear bubble elimination, `mitc3p_condense_residual` now
provides the local Newton algebra for a 20-DOF residual/tangent: it returns
the bubble correction `-Kbb^-1 rb`, condensed residual
`rc - Kcb Kbb^-1 rb`, and Schur tangent. The kernel probe checks these block
identities and its agreement with the existing stiffness-only condensation.
This utility does not solve the local equilibrium iteratively or define how
its orientation is carried and rolled back between increments; the separate
full-integral equilibrium routine described below does solve the local system.

The paper's Eq. (10)--(14) bubble update is now captured by
`mitc3p_bubble_update`: its input is the bubble director at the beginning of
the increment, a convected tangent frame is reconstructed using Eq. (11), and
the two incremental rotations update that director. The probe checks the frame,
unit-length preservation, equivalence with the explicit director rotation,
and noncommuting increment order. A unit director is sufficient kinematic
history because rotation about the director does not change the shell director.
Solver persistence and rollback of this per-element state are not yet wired;
the helper is not called by element assembly. The lifecycle trace shows that
CalculiX's existing `xstate` is serialized in restart files, while
`xstateini` is the increment-baseline array used by stateful material routines
to reconstruct trial state. That pair is the right lifecycle model (committed
baseline plus trial value), but is not a safe storage location because its
dimensions represent material SDVs and integration points. Reusing an SDV
would collide with user data. A solver-level formulation-specific buffer was
prototyped and then removed: generic solver entry points must not allocate or
require MITC state when no such elements are present. State ownership must be
exposed through a generic, optional element-state service instead.

The point current-state strain, B matrix, and strain-Hessian routines now
accept an explicit bubble director. In that mode the 20-column point B matrix
includes the two bubble rotation increments in its convected frame. Probes
check both bubble B columns by centered differences of strain, all 18 corner
Hessian columns with a nontrivial bubble director, and the 2-by-2 bubble block
and all corner/bubble mixed Hessian entries using fixed-base-frame second
differences. The full 20-DOF point Hessian is symmetric. A separate
seven-point/three-point integration path accepts the bubble director and
returns pre-condensation energy, force, material tangent, and full 20-DOF
tangent. Its reference state has zero energy and force; its deformed-state
tangent is symmetric with positive bubble diagonal terms. Energy finite
differences check the integrated bubble force, both bubble diagonal tangent
terms, their cross term, all 36 corner/bubble mixed entries, and all 400
entries of the full 20-DOF tangent against centered force differences. For
bubble force comparisons, the local resultants are pulled back to the fixed
base convected frame using the director-map Jacobian. The local Newton routine
iterates the two bubble equilibrium equations and updates the bubble director
in its convected frame. In force recovery it forms only the 2-by-2 bubble
tangent needed by those iterations, then evaluates the converged corner force
without forming a final tangent. Global assembly retains the full tangent path.
The probe checks the reduced bubble block and force against the full 20-DOF
integral, in addition to convergence and final bubble residual. The element
state path retains and restores the returned director across accepted and
rejected increments.
Within the retained quadrature reference integral, the six assumed-shear tying responses are
evaluated once at each of the three thickness points and reused across the
seven in-plane quadrature points. This cache is local to one integral
evaluation and is refreshed after each bubble-state update; only the
reference-element interpolation coordinates and weights are state-independent.
In the converged full-tangent response, the stress-weighted geometric tangent
is contracted directly: raw normal-strain Hessians are contracted without
forming the full six-component point Hessian, while the assumed-shear stress
weights are transferred to the cached raw shear Hessians at the six ties.
Tie preparation forms only the two raw transverse-shear Hessian channels needed
by that transfer, rather than forming all six strain-Hessian channels and
discarding four. The element integral also prepares the three nodal director
states, their first and second derivatives, and current nodal positions once;
this element-state cache is shared across the in-plane quadrature points and
all six shear ties at each thickness point. It is local to one integral call
and rebuilt when the element state changes.
During bubble local equilibrium, a lighter version of the same cache—director
values, first derivatives, and current nodal positions—is prepared once per
seed solve and reused across its Newton iterations. Nodal director Hessians
are not formed for those local iterations; they are prepared by the converged
full-tangent path only.
The kernel probe compares this tied direct contraction against the original
full-Hessian-plus-contraction path at a deformed state.

The production bubble solve now uses a **preintegrated metric response** for
the existing flat, constant-thickness, StVK formulation with isotropic or orthotropic layers.
Let `Y` contain the two current corner-to-corner edge vectors, three current
corner directors, and the current bubble director. The covariant basis at
every quadrature and tying site is a fixed scalar linear combination of these
six spatial vectors. The 21 upper-triangular entries of `Y^T Y` form `m`.
Including the assumed-shear interpolation, engineering strain is a linear map
of `dm = m - m_reference`. The unchanged material law and seven-by-three rule
therefore give a reference-only 21-by-21 matrix `C` such that:

```text
energy = dm^T C dm / 2
force  = (dm/dq)^T C dm
Kmat   = (dm/dq)^T C (dm/dq)
Kfull  = Kmat + sum_a (C dm)_a * d2m_a/dq2
```

`mitc3p_tl_metric_prepare` folds the original quadrature weights, six tying
sites, stress transform, thickness, and material constants into this matrix.
`mitc3p_tl_metric_eval_cached` evaluates energy, all 20 forces, and either no
tangent, the 2-by-2 bubble block, or the full material/geometric tangent. It
composes the Gram derivatives with the existing director Jacobians/Hessians;
it does not construct dense quadrature-point or tying-site strain Hessians.
The two-seed driver prepares once per element invocation and shares the
read-only matrix across both seeds and all local iterations. It preserves both
seed solves and the existing energy/status selection rule; candidate seeds get
a final force-only evaluation, then only the selected seed gets the full tangent
and condensation. Force recovery remains force-only.
There is no persistent preparation or current-state cache: changes in geometry,
thickness, or material are incorporated on the next call without invalidation
logic, and no new data enter committed/restart state. Preparation cost is
included in the reported local Newton work and total element-call timing.

The quadrature routines remain independently callable reference operators.
The metric probe checks their energy, force, material/full/bubble tangents,
complete seed selection, iteration-limit failure/retry behavior, and timer
neutrality. The algebraic regrouping is not bitwise identical to quadrature;
solver-level result comparisons must use numerical tolerances. This optimized
path does not extend material or geometric capabilities beyond the stated
StVK formulation, nor alter drilling, offset mapping, condensation, seed
selection, residual scaling, or the bubble-state ownership contract.

`mitc3p_tl_stress_transform` is the only conversion from covariant to physical
strain in the nonlinear S3 path (force, tangent, metric preparation and
recovery). It includes the thickness dual factor `2/h` for transverse shear.
The factor was previously missing, so the nonlinear S3 shear stiffness was
scaled by `h^2/4`: correct only for `h=2` in the model's length unit, too soft
for thinner and too stiff for thicker shells. Nonlinear S3 results from before
this correction should be rechecked, especially for short or thick members.
`run_native_linear_limit_test.py` guards it in two unit systems.

S3 and S4 use the same drilling coefficient rule, `G*h*min(1,h**2/A)`
(`mitc3p_drill_gamma`, `mitc4p_drill_gamma`), in linear and `NLGEOM` analysis.
With the former `G*h`, S3 locked on thin warped or curved shells: the thin
twisted beam gave 1.5% (12x2) to 70% (48x8) of the reference deflection, and
the hemisphere at P=400 55% on an 8x8 mesh. `run_native_warped_test.py` covers
both elements.

The bubble solve accepts a residual above its relative tolerance only when
Newton has stopped improving and the residual is below the rounding bound of
the evaluated force (`mitc3p_tl_bubble_noise`); lightly loaded elements could
otherwise never converge. A bubble failure during force recovery requests an
increment cutback through `qa(3)`, as material routines do.

S4 uses one strain field for linear and `NLGEOM` analysis, the MITC4+ element
of Ko, Lee and Bathe, *Comput. Struct.* 185 (2017) 1-14 (`mitc4p_tl_membrane`,
`mitc4p_tl_assumed_current_nodal`). The linear stiffness and stress recovery
are its derivatives at zero displacement. On flat elements the membrane part
equals the displacement-based strain, so the patch test is exact and slender
single-layer membrane beams still lock in in-plane bending. The gain is on
warped elements. This replaces the 2016 MITC4+ field in linear analysis and
the plain MITC4 field that `NLGEOM` used. The twisted beam (t=0.0032, 4x24,
P=0.04) and the hemisphere (P=400) reproduce the published MITC4+ curves, and
the published MITC4 curves when the assumed membrane part is switched off.

Differences from the paper:

- The geometric coefficients are taken from the reference shape, not the
  current one. Results on the published benchmarks are the same to three or
  more digits, and energy, force and tangent are exactly consistent.
- Directors are the element normals, not shared nodal directors.
- Six degrees of freedom per node need a drilling stabilization, which the
  paper does not have. `mitc4p_tl_drilling_energy` penalizes the nodal rotation
  about the normal relative to the polar rotation of the mean surface, with
  coefficient `G*h*min(1,h**2/A)` (`mitc4p_drill_gamma`). The former value
  `G*h` over-constrained warped and thin shells: a thin twisted beam deflected
  0.4% of the reference in linear analysis. Results are insensitive to a
  hundredfold change of the factor around the chosen value.

`NLGEOM` S4 evaluates the membrane, bending and shear response from a
preintegrated matrix, like S3. Every assumed strain is a fixed linear map of
the changes of the 28 products of seven vectors: three shape vectors of the
mean surface and four nodal directors. `mitc4p_tl_metric_prepare` integrates
that map into a 28x28 matrix that depends only on reference geometry,
thickness and material; `mitc4p_tl_metric_eval` returns energy, force and
tangent. The matrix is rebuilt on each call and is not stored.
`mitc4p_tl_drilling_response` gives exact drilling derivatives instead of
finite differences. Force recovery evaluates the force only and no longer
assembles the element. The strain field and quadrature are unchanged:
`mitc4p_tl_integral_nodal` and `mitc4p_tl_drilling_energy/force/tangent` remain
as independent reference operators for the kernel probe.

`OFFSET` in `NLGEOM` rotates the offset vector `d` of each node with the shell
normal, `u_mid = u_ref + R(theta)*d - d` (`mitc3p_offset_state`,
`mitc4p_offset_state`). The tangent contains the second derivative of this map
(`mitc3p_offset_tangent`, `mitc4p_offset_tangent`), and body forces use the
rotated arm with its load stiffness. Linear, modal and buckling analyses use
the derivative at zero rotation. `NLGEOM` previously used that linear map as
well, which misplaced the midsurface by 46% of the offset distance at 1 rad;
older results that combine `OFFSET` with large rotations should be rechecked.
`run_native_shell_output_test.py` checks that the midsurface shape does not
depend on the offset.

S4 accepts `OFFSET` on warped elements. The former planarity check (1e-8 of the
element size) had no kinematic reason. The normals along which the nodes are
moved are shared by neighbouring elements, see `OFFSET` in the section on
orthotropic laminae and laminates; the solver uses `mitc_arm_*` for this, and
`mitc3p_offset_*`, `mitc4p_offset_*` with one element normal remain for the
kernel probes.

### Solver paths of native shells in `NLGEOM`

- `S` output is Cauchy stress in global axes for S3 and S4, at every output time.
  Before this was corrected, S4 wrote second Piola-Kirchhoff stress in undeformed
  axes, and the output at the end of a step used the linear strain formula if the
  last increment was not printed by itself (`FREQUENCY` larger than 1, time
  points). Displacements were not affected.
- Contact and nonlinear MPCs rebuild the matrix structure (`remastruct`,
  `remastructar`), which now knows the native formulations. Before, the native
  shells of such a model had no equations and stayed undeformed without a message.
- Contact surfaces on native shells do not work; such jobs stop in the solver.
  Cyclic symmetry modes (nodal diameters) are rejected.

### Orthotropic laminae and laminates (S3 and S4)

`*SHELL SECTION, COMPOSITE` has the same input as for S8R: per layer the
thickness, an unused field, the material and the orientation, bottom layer
first. `mitc_shell_section` reduces one layer or a laminate to

- five moments `int(Q*x**k dx)`, `k=0..4`, `x=z/h`, of the plane-stress matrix in
  element axes. The linear stiffness uses the first three (A, B, D). The strains
  of the `NLGEOM` element are quadratic in `z`, so all five are exact there; A, B
  and D alone gave an error of 4e-3 in the metric matrix;
- one 2x2 transverse shear stiffness;
- the stiffness at both faces and at the midsurface for stress output.

Only these enter the element (`mitc3p_*_mat`, the metric cache key), so the
number of layers does not matter during Newton iterations: 1 and 60 layers took
0.8 and 0.9 s per iteration on 2560 elements. The former `E,NU` routines are
wrappers.

Conventions and assumptions:

- Material axis 1 is the projection of the first axis of the orientation on the
  element, evaluated at the centroid, or of global x without orientation. If it
  is within 0.1 degrees of the normal, the third axis is projected. Axis 3 is the
  shell normal. This is the rule of the CalculiX manual for expanded shells.
- A layer without orientation uses the `ORIENTATION` of the `*SHELL SECTION`
  card, as the manual says. For S8R the code uses the orientation of the
  previous layer instead.
- The transverse shear stiffness follows from the shear stresses that balance
  the bending stresses, `d(s13)/dz=-d(s11)/dx-d(s12)/dy`, for cylindrical bending
  about the axes of layer 1. It is 5/6 of the modulus for one layer. For a
  sandwich with skin/core modulus ratio 1000 the 5/6 rule would give 30% of the
  deflection. Thick skins on a soft core that bend on their own near clamps are
  outside shell theory: 3.5% too soft in that case, 0.8% at twice the length.
- Mass, body forces and Coriolis terms act at the centre of mass of the layers.
  In `NLGEOM` centrifugal forces follow its current position. The centrifugal
  softening of the stiffness is used in `NLGEOM` and frequency steps, not in a
  linear static step; this is the rule for all CalculiX elements. Before this was
  corrected S3 and S4 used the undeformed position in `NLGEOM`, the softening in
  linear static steps, and the reference surface instead of the centre of mass
  as position with `OFFSET`.
- A `*STEP, PERTURBATION` with `*FREQUENCY` after an `NLGEOM` step uses the exact
  tangent at the deformed state, including the bubble director of S3; rotary
  inertia and offset arm turn with the shell (`mitc_current_mass`). Frequencies
  do not change if the shell is turned rigidly, and agree within 1% with S8R for
  a rotating strip bent by half its length. The state is marked as nonlinear in
  `.elstate` (version 2), so it also holds for further frequency steps and after a
  restart. After a linear static step the stiffness is that of the undeformed
  shell plus the initial-stress stiffness, because the displacements of a linear
  solution would give false membrane stresses.
- The load stiffness of a pressure is used in `NLGEOM` and preloaded frequency
  steps only. It used to enter linear static steps as well, whose result was then
  not proportional to the pressure (5% at 9 times the buckling pressure of a
  clamped curved panel).
- `OFFSET`: the element is evaluated on its midsurface, whose nodes are those of
  the input moved along a normal shared by the smoothly connected elements
  (`mitc_normals.c`, `mitc_midsurface`): elements with a common edge and normals
  within 40 degrees, weighted with the corner angles. A web at a skin or a sharper
  edge keeps its own normal, and there the midsurfaces do not meet, as before. The
  input nodes follow by finite rotations of the arms (`mitc_arm_state`). A panel
  with the nodes on the outer surface gives the frequencies, buckling loads and
  large deflections of the same panel with the nodes at mid-thickness within 0.4%
  (cylinder and sphere, thickness/radius 0.05; variable thickness). With one
  normal per element, as before, curved shells were too flexible by `h/(2*R)` in
  bending on any mesh, and variable thickness gave spurious forces.
- At the boundary of a curved shell the normal is the mean of one side only, which
  tilts it by half the angle between two elements; the effect vanishes with the
  element size. Curved parts need elements of less than 40 degrees.
- Body forces act at the centre of mass, on the turning offset arm. This also
  enters `*BUCKLE`, for the buckling load and for the body forces of an `NLGEOM`
  preload of the same job; after a restart directly into a buckling step the
  latter are not known and left out.
- Limits: the stresses and strains of a mode shape and the Coriolis matrix with
  `OFFSET` refer to the undeformed shell.
- S4 uses the same section data as S3. Its strain is a quadratic polynomial of
  the thickness coordinate at every Gauss point, so the five moments of the
  plane-stress stiffness integrate the preintegrated S4 response exactly
  (`mitc4p_tl_metric_prepare_mat`), for one isotropic layer as for a laminate.
  The linear stiffness is the tangent of that response at zero displacement.
- The initial-stress stiffness of a laminate uses the linear stress distribution
  with the same section force and moment (section points 13 to 18), not the face
  stresses.
- `NLGEOM` applies the same matrices to the Green-Lagrange strain in reference
  axes, so the material axes turn with the shell. The drilling stabilization uses
  the mean `G12`.

#### Output

- `*EL PRINT` writes `S`, `E`, `ME` and `COORD` of a laminate at the bottom and the
  top of every layer: point `6*(layer-1)+2*(point-1)+1` (bottom) or `+2` (top),
  layer 1 at the bottom.
- `GLOBAL=NO`, the default of `*EL PRINT` as for all CalculiX elements, writes S3
  and S4 results in local axes: material axis 1 of the layer, or the projection
  of global x without orientation; axis 3 is the shell normal. In `NLGEOM` the
  axes of the stresses turn with the shell, unlike those of expanded shells;
  the Green-Lagrange strains refer to the undeformed axes. The name of the
  orientation is printed at the end of the line.
- `*EL FILE, GLOBAL=NO` does the same for `S`, `E`, `SNEG`, `SMID` and `SPOS` of
  shells with one layer. As elsewhere in CalculiX this needs at least one
  `*ORIENTATION` in the model.
- The `.frd` file has no stresses and strains of composite shells, because it
  holds one value per node and a mean would mix different plies where layups
  meet. Other elements keep theirs, also at shared nodes. A request gives a
  warning that points to `*EL VTU`.
- The transverse shear stresses of the layers are in equilibrium with the bending
  stresses: continuous at the interfaces and zero at the faces. The transverse
  shear strain, and the shear stress of a single layer, are section means.
- Section points in `stx`/`eme`: S3 1-6 faces, 7-9 midsurface, 10-12 surface axes,
  and for a laminate 13-18 linear section stress and 19-36 the strains and the
  deformation gradient, from which `mitc_layer_output` recovers the layers when
  they are written. S4 uses 1-8, 9-12 and 13-16,
  for a laminate also 17-24 linear section stress and 25-29 the displacements of
  the midsurface, from which the layers are recovered. The memory therefore does not
  depend on the number of layers: 100000 S3 elements with 60 layers need 3.5 GB
  at the peak of a linear analysis, as with one layer.

#### `*EL VTU`

```
*EL VTU, ELSET=BLADE, FREQUENCY=2
S, E, URMAX
```

writes `<job>_<elset>.<n>.vtu` and the time series `<job>_<elset>.pvd` for ParaView
(`elvtu.c`); without `ELSET` all elements, `<job>_elements`. Written are native S3
and S4 shells, all C3D solids and the solids into which CalculiX expands other
shells, plane elements and beams. It is a
step card for static, dynamic, frequency and buckling steps, placed after the
procedure card. It can be repeated for other sets, holds for the next steps
until a step contains new `*EL VTU` cards, and has to be repeated after a restart.
`FREQUENCY` is the one CalculiX shares between all output cards: the last one of
the step counts.

- Every element has its own nodes. Section-point values are extrapolated to
  them within the element and never averaged, so jumps between layups and
  between elements remain visible. `NODE` and `ELEMENT` are the numbers of the
  input; `U` and `ROTATION` are the nodal displacements for warping.
- Generated `RIGID` MPCs add VTK line cells from each selected dependent node
  to its reference node. The line endpoints have their node labels and
  displacement/rotation values in point data, so reference-node `U` is
  available for warping and inspection even when the reference node belongs to
  no element. Spider lines are included only when their dependent node occurs
  in the selected element set. Their `ELEMENT` value is `-1`, `NPLIES` is zero,
  and element/ply result arrays are NaN at the extra line points; line-cell
  utilization arrays are NaN (integer ply/mode fields are zero).
- Solids have `S`, `S_MISES` and `E` extrapolated within the element, with jumps
  between the elements, and `S_AVG`, `S_AVG_MISES`, `E_AVG`, the mean at the node
  over all solids of the model with the same material. The difference of the two
  shows where the mesh is too coarse. The extrapolation is that of the `.frd` file
  (`extrapolate.f` supplies the matrices); its nodal values are `S_AVG` except
  where different materials meet, which it averages. `E` of solids is the total
  strain. Global axes, Cauchy stress in `NLGEOM`.
- No stresses: layers of expanded composite shells (S8R, S6) and beam sections with
  their own integration scheme.
- All elements of a file have all arrays: with solids and thick layups in one file
  the empty ply values of the solids take space; separate element sets avoid it.
- Layered elements (`COMPOSITE`, or one orthotropic layer) have `S_PLY001`.. with
  `S11 S22 S12 S13 S23` and `E_PLY001`.. with `E11 E22 E12` (tensor shear), at the
  bottom (`_BOT`) and the top (`_TOP`) of the ply, in its material axes.
- Isotropic elements have `S_BOT`, `S_TOP`, `E_BOT`, `E_TOP` in global axes and
  `S_BOT_MISES`, `S_TOP_MISES`.
- `URMAX` is the largest utilization ratio of the element over all plies, with
  `URMAX_PLY` (its ply, 1 at the bottom) and `URMAX_MODE`; `UR` gives `UR_PLY001`.. with `UR FIBRE INTERFIBRE
  MODE` per ply (see below). They are cell data and not written for eigenmodes.
  `URMAX` takes 12 bytes per element, `UR` 16 per ply and element.
- `PART` writes the integer cell data `part_id`, the number of the `*ELEMENT` card in
  the order of the deck; the field data `part_names` lists the numbers and `ELSET`
  names, one string per part (ParaView repeats single-valued field data in every
  tooltip). Spider lines, and all elements after a restart, have `part_id` 0.
- `CSTR` writes `CPRESS`, `CSHEAR1`, `CSHEAR2` and `CDIS` writes `COPEN`, `CSLIP1`,
  `CSLIP2`, the nodal values of the `CONTACT` block of the `.frd` file, and `CSLIP`,
  the magnitude of the net (not accumulated) slip. Only slave
  nodes have values, others are NaN. Slave nodes without contact element have zero
  stresses and NaN for the opening and slip. See the `*EL VTU` entry of the manual.
- An element without a result has NaN there. `NPLIES` is the number of layers.
- Values are 32-bit, uncompressed. `S` takes 120 bytes per layer and S3 element,
  160 per S4 element: 736 MB for 100000 S3 elements with 60 layers.

#### Utilization ratio of plies: `*FAIL STRESS`, `UR`

```
*MATERIAL, NAME=UD
*ELASTIC, TYPE=ENGINEERING CONSTANTS
...
*FAIL STRESS, CRITERION=PUCK, FIBER=CARBON
Xt, Xc, Yt, Yc, S
```

gives the strengths of a unidirectional ply (compressive ones with either sign)
and the failure criterion, which has no default. `PUCK` is the only one so far.
The criterion belongs to the material, so plies may use different ones.
`UR` is the ratio by which all stresses can be divided until the ply just fails
after that criterion: at 0.9 the load can rise by 11%, if the stresses are proportional to
the load. `*EL PRINT` label `UR` prints element, ply, `UR`, its fibre and
inter-fibre part and the mode; `*EL VTU` has `UR` and `URMAX`.

Modes are numbered 10 times the criterion plus the mode, Puck 11 to 15. The names
are printed by `*EL PRINT` and are in the field data `UR_MODES` of the VTU file.
A new criterion is added in `mitc_ply_failure.f` and `failstresss.f`; the output
and the restart file need no change. The material must be linear elastic,
isotropic or orthotropic: other constants use the same storage.

Puck (`mitc_puck.f`):

- Fibre failure: `|s11|/Xt` or `|s11|/Xc` (`PUCK_FT`, `PUCK_FC`).
- Inter-fibre failure: the largest exposure of all planes parallel to the fibres,
  including `s13` and `s23` (`PUCK_A`: opening crack; `PUCK_B`: crack closed
  by transverse pressure; `PUCK_C`: the same on an inclined plane, which can wedge the
  laminate apart). For `s13=s23=0` these are the plane-stress formulas of Puck and
  Schuermann (1998).
- Slopes of the fracture envelope `p(perp,par)+`, `p(perp,par)-`: 0.35, 0.30 with
  `FIBER=CARBON` and 0.30, 0.25 with `FIBER=GLASS`; a second data line with two
  values replaces them. `p(perp,perp)` follows from `p(perp,par)-`.
- A fibre stress above half of the strength lowers the inter-fibre strength
  (VDI 2014 Part 3, `s=m=0.5`).
- `UR` is the largest value of the section points at the bottom and the top of
  the ply. Plies without `*FAIL STRESS` have no value: a core is not checked.
- Not included: residual stresses from curing, in-situ strengths, delamination,
  skin wrinkling and any loss of stiffness after the first failure. The strengths
  do not depend on temperature.
- The evaluation takes 12 s for 100000 S3 elements with 60 plies (8 threads).

`run_native_puck_test.py` compares with a published example, the plane-stress
formulas in all five modes and a fine search over the planes.

#### Restart

A restart with native S3 or S4 shells needs `<job>.elstate` of the previous job
next to `<job>.rin`: copy it together with `<job>.rout`. Without it the run stops.
Before this check it continued without the shells and gave zero displacements.

`run_native_lamina_test.py` and `run_native_laminate_test.py` compare with
laminate theory, a layered plane-stress mesh and S8R. In buckling analyses
several modes should be requested: with one mode the eigenvalue solver missed the
lowest one on a thick plate, also with S4 and S8R.

Linear buckling still builds its initial-stress stiffness on the element
projected to its mean plane; warped elements are not qualified there.

S4 contributes its nodal forces to the average force used by the convergence
check, like S3 and solids. It previously contributed zero, which required an
almost exactly zero residual.

The working kinematic contract uses the current total global nodal rotation
vector provided at the element call to reconstruct each corner director and
chains the MITC3+ current-frame incremental kinematics through the
rotation-vector derivative. The independent bubble director is internal
element state carried through the element-state path; the force-recovery
optimization does not change its updates or rollback behavior.

### 3. Formulation-specific kernels

Each target provides its own explicitly named routines for:

- shape functions and derivatives for its topology;
- quadrature and interpolation of geometry and primary fields;
- membrane, bending, and transverse-shear strain operators;
- assumed tensorial strain construction and tying-point interpolation;
- drilling treatment and any stabilization or enhanced membrane modes;
- formulation-specific checks and state/result recovery.

Large-displacement work is intended to establish reusable solver-facing and
material-facing services for MITC3+, MITC4+, MITC6, and MITC8. Sharing must not
collapse their distinct finite-rotation shell kinematics, assumed-strain
fields, tying schemes, or formulation-specific linearizations into a generic
element kernel. MITC3+ should be the first consumer and should exercise the
shared contract before it is treated as reusable infrastructure.

Candidate routine families are `mitc4p_*`, `mitc6_*`, and `mitc8_*`. Names and
interfaces are provisional. A dispatch by formulation is acceptable; hidden
global state and shared mutable scratch storage are not.

## Draft evaluation contract

The API should express one element evaluation with normalized inputs and
outputs, independent of the legacy size and argument ordering of the
CalculiX-facing wrapper. Conceptually it needs:

**Inputs:** formulation identifier; reference geometry and nodal ordering;
current nodal translations/rotations and any required previous state; section
and material data; integration/analysis options; material integration-point
state; and a formulation-owned element-state record with its schema/version.

**Outputs:** element internal force/residual; tangent matrix; mass matrix when
requested; updated integration-point state; updated formulation-owned element
state; recoverable output quantities; and an explicit status/error code. The
evaluator should not commit state itself: it returns trial state, while the
solver controls acceptance and rollback.

### Formulation-owned element state lifecycle

Do not store internal MITC variables in material `*DEPVAR` entries. The first
implementation of the neutral service is in `src/element_state.[ch]`. It uses
registered per-formulation record sizes and schema versions, rather than a
fixed maximum MITC stride. Each element's record is independently addressable;
stateless elements have no record. If no stateful types are present, the
service allocates no payload arrays. Formulation initializers are callbacks
and receive formulation-owned context for reference geometry or other input.
The service owns committed, increment-baseline, and trial copies.

The lifecycle is:

1. On a new analysis, initialize the committed record for each MITC element.
   For MITC3+, store the unit bubble director (three components); this is safer
   than storing two frame coordinates whose meaning changes with the director.
2. At increment start, snapshot committed state into the increment baseline.
   Each equilibrium evaluation starts from that baseline and returns a trial
   record; repeated Newton iterations must not cumulatively apply the same
   bubble increments.
3. On increment acceptance, copy converged trial state to committed state. On
   cutback/rejection, discard trial state and restore the increment baseline.
4. Restart files serialize committed state only. Trial state is reconstructed
   from the committed record after restart. Extend the restart format with a
   versioned optional section; old restart files initialize newly introduced
   MITC state from reference geometry rather than reading absent records.

The service implements begin, reset-trial, accept, and reject operations. Its
probe covers an empty/stateless model, mixed variable-width schemas, initializer
dispatch, trial reset between equilibrium evaluations, rejection, and
acceptance. The older `mitc_state_*` Fortran helpers remain kernel probes; they
are not the generic solver service. The optional generic handle is now threaded
through `CalculiXstep` to `nonlingeo`. The implicit lifecycle calls begin at
increment setup, reject on cutback, and accept on convergence; a null handle is
a no-op. The service is not yet created by the native solver or passed to
element assembly, and restart serialization/migration remain outstanding.
Element evaluation must still reset trial state from its increment baseline
before every equilibrium evaluation.

MITC3+ now has the formulation initializer `mitc3p_state_init`, which stores
the oriented unit reference normal as the three-component bubble-director
record (schema v1). The probe checks initialization on a flat triangle. This
hook can supply initial state for new analyses and is the proposed migration
default when reading an older restart with no MITC state section.

The existing CalculiX `xstate` array is restart-written, and `xstateini` is
used as a baseline by material routines, but both are dimensioned as
integration-point material state. `e_c3d_mitc3p` currently receives neither.
The element-state service is optional and formulation-neutral: models without
registered stateful element types allocate no record payload. The `CalculiXstep`
interface accepts a nullable generic service pointer; the native executable
currently passes `NULL` because no formulation registers state there yet. Each
formulation can register its own schema and initializer with the generic
service; no MITC-specific solver branch is required.
The restart stream is sequential unformatted and currently writes a single
`Version 2.24` tag; adding records therefore needs explicit version-aware read
handling and compatibility tests, not just another unconditional write. No
generic element-state service is currently wired into restart I/O. Before
assembly work, `nonlingeo.c` provides a concrete implicit-solver lifecycle:
it snapshots `xstate` to `xstateini` at increment setup (around lines
1723--1727), and restores `xstate` from `xstateini` on cutback (around lines
3838--3839). On acceptance, the converged `xstate` becomes the next baseline
when the next increment snapshot is taken. A dedicated MITC field should mirror
those boundaries rather than commit from inside element assembly. This is
evidence for the implicit NLGEOM path only; the field is not yet allocated or
passed through its element dispatch. Start there, then trace and test other
solver paths separately before claiming dynamic or cross-formulation support.

An internal evaluation API could be named `mitc_shell_eval`, with
explicit helper contracts for geometry, formulation kinematics/assumed strains,
section response, and recovery. The final argument list should be chosen only
after tracing the CalculiX material and state interfaces and deciding the
linear/nonlinear state contract. Keep the implementation compatible with the
repository's established Fortran build conventions unless the build is
deliberately changed.

## Preliminary formulation/API audit

### Formulation references and decisions

- **MITC4+:** Ko, Lee, and Bathe, “The MITC4+ shell element and its
  performance,” *Computers & Structures* 169 (2016), 57–68,
  [doi:10.1016/j.compstruc.2016.03.002](https://doi.org/10.1016/j.compstruc.2016.03.002).
  The paper’s distinguishing feature is an assumed membrane-strain field in
  addition to MITC shear treatment. Its geometric-nonlinear extension is Ko,
  Lee, and Bathe, “The MITC4+ shell element in geometric nonlinear analysis,”
  *Computers & Structures* 185 (2017), 1–14,
  [doi:10.1016/j.compstruc.2017.01.015](https://doi.org/10.1016/j.compstruc.2017.01.015).
  The first implementation should name which linear and nonlinear variants it
  follows; the nonlinear reference does not make nonlinear support automatic
  in our solver.
- **MITC6:** The selected S6 formulation is the improved six-node triangular
  shell formulation of D.-N. Kim and K.-J. Bathe, “A triangular six-node shell
  element,” *Computers & Structures* 87 (2009), 1451–1460,
  [doi:10.1016/j.compstruc.2009.05.002](https://doi.org/10.1016/j.compstruc.2009.05.002).
  The paper presents an improved formulation intended to address instability
  associated with the earlier MITC6a element. The 2004 Lee–Bathe paper,
  “Development of MITC isotropic triangular shell finite elements,”
  *Computers & Structures* 82 (2004), 945–962,
  [doi:10.1016/j.compstruc.2004.02.004](https://doi.org/10.1016/j.compstruc.2004.02.004),
  and Beirão da Veiga, Chapelle, and Paris Suarez, “Towards improving the MITC6
  triangular shell element,” *Computers & Structures* 85 (2007), 1589–1610,
  [doi:10.1016/j.compstruc.2007.03.003](https://doi.org/10.1016/j.compstruc.2007.03.003),
  remain comparison/context references. Before coding, extract and document
  the 2009 paper's precise interpolation, tying scheme, quadrature, and
  kinematic assumptions; do not infer them from the generic MITC6 name.

- **MITC3+:** The selected initial S3 target is the linear formulation in
  Y. Lee, P.-S. Lee, and K.-J. Bathe, “The MITC3+ shell element and its
  performance,” *Computers & Structures* 138 (2014), 12–23,
  [doi:10.1016/j.compstruc.2014.02.005](https://doi.org/10.1016/j.compstruc.2014.02.005).
  The local source PDF is retained at
  `work/references/mitc-shell-papers/Lee_Lee_Bathe_2014_MITC3plus_shell_element_performance.pdf`.
  This selection is specifically the 2014 linear MITC3+ element, not the
  separate MITC3i element, later membrane interpolation-cover enrichments, or
  the later geometric-nonlinear extension.

  The planned large-displacement extension is the total-Lagrangian MITC3+
  formulation in H.-M. Jeon, Y. Lee, P.-S. Lee, and K.-J. Bathe, “The MITC3+
  shell element in geometric nonlinear analysis,” *Computers & Structures* 146
  (2015), 91–104, doi:10.1016/j.compstruc.2014.09.004. It uses incremental
  director rotations, Green–Lagrange strains, and the same assumed covariant
  transverse-shear interpolation at the six MITC3+ tying points. This is a
  geometric-nonlinearity extension only; it does not imply support for finite
  material strains, plasticity, or other nonlinear constitutive laws.

  Qualification must go beyond accepting `NLGEOM=YES`: the solver-facing path
  must use the current solution state, produce consistent internal forces and
  material/geometric tangent terms, and recover stresses from the same strain
  measure. Regression coverage should include rigid-body rotation objectivity,
  a nonlinear load–displacement benchmark with large rotation, and convergence
  and equilibrium checks. The current second-order-tangent smoke test is not
  evidence of large-displacement support and must not be used as the acceptance
  test.

  The paper's flat triangular reference coordinates are `h1=1-r-s`, `h2=r`,
  `h3=s`. Its cubic bubble is `f4=27*r*s*(1-r-s)` and the corner interpolation
  functions are `fi=hi-f4/3`, `i=1..3`. Two internal bubble rotations enrich
  bending and transverse shear; they do not enrich midsurface translations and
  are statically condensed at element level. The paper's assumed covariant
  shear field uses interior ties A `(1/6,2/3)`, B `(2/3,1/6)`, and C
  `(1/6,1/6)` for its constant part, and ties D `(1/3+d,1/3-2d)`, E
  `(1/3-2d,1/3+d)`, F `(1/3+d,1/3+d)` for its twisting part, with the published
  `d=1/10000`. The paper uses a seven-point triangle rule for stiffness
  integration. These values must be transcribed into executable tests and
  independently checked against the printed equations before the kernel is
  accepted.

  The paper formulation has two director rotations per vertex and no nodal
  drilling rotation. CalculiX's direct-shell route uses six DOFs per vertex;
  a separate S3 drilling treatment is therefore a project integration choice,
  not part of the cited MITC3+ formulation. The MITC4+ Hughes–Brezzi drilling
  term must not be copied without a triangle-specific derivation and tests.
  Likewise, offset-aware mapping must be applied consistently to the three
  corner nodes while the two internal bubble rotations are condensed locally.
- **MITC8:** Bathe and Dvorkin, “A formulation of general shell elements—the
  use of mixed interpolation of tensorial components,” *International Journal
  for Numerical Methods in Engineering* 22 (1986), 697–722,
  [doi:10.1002/nme.1620220312](https://doi.org/10.1002/nme.1620220312), is a
  direct primary source for the MITC8 described here: its Section 4 presents
  an eight-node serendipity quadrilateral with no central node, separate
  in-layer and transverse-shear strain interpolations, and 3 x 3 mid-surface
  integration. An eight-node shell can also be constructed by statically
  condensing the internal node/DOFs of a nine-node formulation (sometimes
  described as condensed MITC9). That is a distinct construction, not another
  name for the Bathe–Dvorkin MITC8; its condensation and assumed-strain
  operations must be verified from its own source before treating it as
  equivalent.
- **MITC6 integration practice:** Bathe and Lee, “Measuring the convergence
  behavior of shell analysis schemes,” *Computers & Structures* 89 (2011),
  285–301, [doi:10.1016/j.compstruc.2010.09.007](https://doi.org/10.1016/j.compstruc.2010.09.007).
  The paper identifies 7-point integration as the usual rule for six-node
  triangular shell elements in its discussion of shell-surface integration.
  This supports the project default but does not, by itself, prove that every
  published MITC6 variant uses the identical rule.

These are formulation leads, not a final element specification. The Phase 0
deliverable should record the selected source for each element, its exact
assumed-strain spaces and tying points, node order, quadrature, drilling
stabilization, and stated supported analysis regime. External implementations
remain references only; source reuse requires a separate license review.

### Formulation details verified from the downloaded papers

- **MITC4+ (2016 linear formulation):** retain the standard four-node shell
  geometry, displacement interpolation, and MITC4 transverse-shear treatment.
  Subdivide the mid-surface into four non-overlapping flat triangular domains;
  compute their membrane strains, transport them to the element natural basis,
  and tie an assumed membrane field at four symmetric edge points. The
  resulting membrane field is linear in the natural coordinates (the
  bilinear `r*s` coefficient is zero). The center point is derived from
  corner-node geometry using the paper's area-weighted construction and is
  not an additional DOF. The paper uses 2 x 2 x 2 Gauss integration. Its
  benchmarks show the intended gain primarily for distorted curved shells;
  the in-plane Cook test remains comparable to MITC4. The nonlinear 2017
  extension is a separate formulation audit item before nonlinear support is
  claimed.
- **MITC4+ drilling in CalculiX (project decision):** retain six global
  mechanical DOFs per node and use a coupled Hughes–Brezzi drilling treatment,
  tying the director-normal drilling rotation to the in-plane displacement
  spin in the element tangent frame. Do not remove global DOF 6 or add an
  uncoupled nodal drilling spring. This is a solver-facing six-DOF realization
  of the five-natural-DOF shell kinematics, not a claim that the 2016 paper
  uses an independent drilling field. **Initial implementation choice:**
  follow the simple OpenSees `ShellMITC4` strategy: derive the drilling
  coefficient from the minimum eigenvalue of the initial 3-by-3 in-plane
  membrane tangent and fully integrate the drilling contribution with the
  MITC4+ 2-by-2 in-plane rule. For isotropic plane stress this coefficient is
  the membrane shear rigidity `G*t`. This is a formulation choice to test,
  not an assertion that it is universally optimal. A local-frame prototype is
  present in `mitc4p_sub.f`; the kernel wrapper derives the coefficient from
  its supplied membrane tangent, but it is not an enabled element formulation.
  A local/global stiffness transformation prototype is also present; its
  solver-level element-frame convention and section-tangent extraction remain
  to be validated and integrated. Before integration, verify six rigid-body
  modes,
  absence of additional zero-energy modes, orientation invariance, and
  targeted stiffening behavior below.
- **Improved MITC6 (2009):** use the six-node triangular geometry and
  displacement interpolation and retain the original MITC6a membrane and
  transverse-shear interpolation spaces and tying scheme. The improvement is
  to evaluate the interpolated covariant strain components in an
  element-constant basis taken at the triangle centroid, while computing
  geometry and displacement-based tying strains from their varying fields.
  The flat/straight-sided plate case therefore reduces to the original MITC6;
  for curved shells the paper reports removal of the earlier oscillatory
  instability without a stabilization parameter. It reports no spurious
  single-element zero-energy modes and passing isotropy and membrane/bending
  patch tests, but does not claim uniformly optimal convergence in every
  shell case. The numerical study is linear; nonlinear extension is stated
  as possible, not demonstrated there. Extract exact tying coordinates and
  quadrature into implementation tables before coding.
- **MITC8 (1986):** use the eight-node serendipity quadrilateral shape
  functions for geometry/displacements/rotations. Interpolate the three
  in-layer covariant strain components independently from the two transverse
  shear components, tying interpolation coefficients to displacement-derived
  strains. The in-layer interpolation is built from the eight-node functions
  with scaled natural coordinates (`a = 1/sqrt(3)`); shear interpolation uses
  its own edge/center tying locations. The paper uses 3 x 3 mid-surface
  Gauss integration and describes a total-Lagrangian geometric nonlinear
  implementation under small-strain assumptions. Its nodal kinematics have
  five natural DOFs; a six-DOF solver interface must handle the drilling
  rotation without silently adding a formulation-changing stiffness.

The paper-coordinate tying tables and initial analysis-regime decision are
recorded below. Remaining formulation checks include a symbol-level MITC6
source cross-check against Lee–Bathe (2004), final symbol/node-order
cross-checks for all three elements, and the solver-side drilling and
integration contracts; these remain prerequisites to coding the affected
kernels.

### Tying-point and quadrature tables (paper-coordinate convention)

The following tables use the papers' natural coordinates. They are not yet a
solver node-order specification: the adapter must explicitly map CalculiX
connectivity to each paper's local node order and test orientation invariance.

| Formulation/component | Tying coordinates and interpolation | Mid-surface integration |
| --- | --- | --- |
| MITC4+ membrane, 2016 | Four triangular-domain covariant membrane strains transported to the parent basis. Tie at A `(0,+1)`, B `(0,-1)`, C `(+1,0)`, D `(-1,0)`. For each in-plane component, interpolate `a + b*r + c*s`, with `a=(A+B+C+D)/4`, `b=(-D+C)/2`, `c=(-B+A)/2`; the `r*s` coefficient is zero. | `2 x 2` Gauss on the parent surface, with two Gauss points through thickness in the paper's `2 x 2 x 2` rule. |
| MITC4+ transverse shear | Classical MITC4 edge ties: `gamma_rz` at `(0,+1)` and `(0,-1)`, linear in `s`; `gamma_sz` at `(+1,0)` and `(-1,0)`, linear in `r`. | Same rule as above. |
| Improved MITC6 in-layer | Let `p1=1/2-1/(2*sqrt(3))`, `p2=1/2+1/(2*sqrt(3))`. `e_rr` ties on `s=0` at `r=p1,p2`; `e_ss` ties on `r=0` at `s=p1,p2`; `e_qq=1/2(e_rr+e_ss)-e_rs` uses the common point `(1/3,1/3)`. Interpolation spaces are `e_rr=a+b*r+c*s`, `e_ss=a+b*r+c*s`, and `e_qq=a+b*r+c*(1-r-s)`. Evaluate tied covariant components in the element-constant centroid basis `(g_r,g_s,g_t)(1/3,1/3,t)` as specified by Eqs. (12)-(13), not the varying basis. | **Project choice:** 7-point triangle rule for the default in-plane integration. This is not attributed to the 2004 or 2009 paper. Provide a higher-order option for verification. |
| Improved MITC6 transverse shear | `e_rt`: two edge ties on `s=0` at `r=p1,p2` plus the common tying point `(1/3,1/3)`; `e_st`: two edge ties on `r=0` at `s=p1,p2` plus the same common point. Spaces are `e_rt=a+b*r+c*s+s*(d*r+e*s)` and `e_st=a+b*r+c*s-r*(d*r+e*s)`. | As above; do not infer from the paper's benchmark mesh. |
| MITC8 in-layer | For `a=1/sqrt(3)`, use the eight serendipity interpolation locations scaled by `a`: corners `(±a,±a)` and midsides `(0,±a),(±a,0)`. The three in-layer tensor components are independently interpolated with the eight-node serendipity functions evaluated at `(r/a,s/a)` and tied to displacement-derived covariant strains at those locations. | `3 x 3` Gauss on the mid-surface. The cited article reports a two-point thickness integration in its examples; section/material integration remains a separate contract. |
| MITC8 transverse shear `e_rt` | Edge ties at `(±a,+1)` and `(±a,-1)`; an interior center tie at `(0,0)` supplies the mean correction from the pair `RA/RB=(+a,0),(-a,0)`. The explicit interpolation functions are Eqs. (19)-(20) of Bathe–Dvorkin (1986). | Same rule as above. |
| MITC8 transverse shear `e_st` | Edge ties at `(+1,±a)` and `(-1,±a)`; an interior center tie at `(0,0)` supplies the mean correction from `SA/SB=(0,+a),(0,-a)`. The explicit interpolation functions are Eqs. (21)-(22) of Bathe–Dvorkin (1986). | Same rule as above. |

The MITC6 figure/table coordinates need one final symbol-level check against
Lee–Bathe (2004), which is the source for the inherited interpolation. The
formulation text reviewed in the 2004 and 2009 articles does not state the
in-plane rule, but Lee, Bathe, and coauthors' later convergence study lists
7-point integration as the usual rule for six-node triangular shell elements.
Thus the project's 7-point default agrees with published practice, although
the later summary is not a direct attribution of a precise quadrature rule to
every MITC6 variant. The 2009 improvement changes the evaluation basis, not the
inherited interpolation definitions. For MITC8, the source explicitly uses five natural
DOFs and warns that a sixth drilling DOF requires either a solver-supported
five-DOF treatment or an artificial rotational spring. No drilling stiffness
is approved by this audit.

### Initial analysis regime decision

The initial implementation and acceptance scope for **all three** new
elements is small-displacement linear elastic analysis. This is a staged
software/integration decision, not a claim that the source formulations are
limited to linear use: the 2017 MITC4+ paper derives total-Lagrangian nonlinear
assumed strains and tests large rotations; Bathe–Dvorkin (1986) reports a
total-Lagrangian MITC8 implementation under small-strain assumptions; Kim–Lee–
Bathe (2009) presents linear MITC6 tests and says nonlinear extension is
possible, but does not demonstrate it. Nonlinear support remains out of scope
until each element has a solver-consistent rotation/state contract, a
consistent tangent, and separate nonlinear verification. The six-DOF/drilling
mapping is an additional open gate, especially for MITC8.

### MITC6 project quadrature decision

Use the symmetric 7-point triangle rule as the default in-plane rule for
S6/MITC6. This is an explicit project choice supported by later published
practice: Bathe and Lee (2011) list 7-point integration as the usual rule for
six-node triangular shell elements. The reviewed 2004 and 2009 formulation
texts do not directly tie a precise rule to every MITC6 variant, so retain that
provenance distinction. Locking resistance is to come from the assumed-strain
formulation, not from reduced integration. The 7-point rule is a higher-order
choice than CalculiX's current S6 in-plane rule, not a prerequisite for MITC
locking resistance.

A six-point degree-4 triangle rule may be exact for the idealized flat,
affine-geometry, constant-property polynomial stiffness integrand, whose
assumed membrane, bending, shear, and drilling operators have at most
quadratic variation. Treat that as a conditional polynomial-exactness result,
not evidence that six points are sufficient for curved/distorted geometry or
all section/material terms. Keep the 7-point default and compare against a
higher-order verification rule on non-ideal geometries.

The legacy CalculiX S6 integration path is now source-traced: `gen3delem.f`
maps S6 to the 15-node wedge topology (`C3D15 L`), and `e_c3d.f` uses the
9-point wedge rule `gauss3d8` for it. This is the product of the three-point
triangle rule at `(1/6,1/6)`, `(2/3,1/6)`, `(1/6,2/3)` and three-point
Gauss integration through thickness. Those in-plane coordinates match
CalculiX `gauss2d5` and the three-point rule in Bathe's Table 5.8. The S6
legacy rule is not the one-centroid/two-thickness-point rule; that branch is
for the linear S3/C3D6 wedge. Accordingly, the 7-point MITC6 project choice
will change in-plane integration relative to legacy S6 while retaining a
separate through-thickness rule.

The quadratic triangle interpolation in `shape6tri.f` has corners at
`(0,0)`, `(1,0)`, `(0,1)` and midsides at `(1/2,0)`, `(1/2,1/2)`, `(0,1/2)`.
This matches the standard six-node triangular reference topology used by the
MITC6 tying diagram; connectivity still needs an explicit adapter/orientation
test before the mapping is treated as complete.

### Expanded route, pure shells, and later hybrid routing

Preserve the current expansion path for the initial omitted-option default and
when `FORM=EXPANDED` is specified. The explicit `EXPANDED` value
continues to request that behavior even if a future release changes the
omitted-option default. Every explicitly selected non-expanded formulation
must use a **pure shell route with no continuum expansion** unless/until a later
hybrid policy explicitly classifies it otherwise. Evaluate from the original shell
  midsurface connectivity and section data, assemble shell DOFs directly, and
keep the existing element labels. Do not make the pure-shell vertical slice
depend on hybrid/contact classification.

Selective expansion belongs to a later hybrid-shell stage. That stage may
classify individual elements for expansion based on contact participation or
other explicitly audited solver-side conditions. Such decisions must be made
before the legacy connectivity rewrite, and the hybrid policy must preserve
correct shell/solid coupling, constraints, loads, and recovery. No expansion
heuristic beyond the TIE trigger below is specified or approved by the present
Phase 0 audit.
Future formulations should join the same explicit-formulation direct-shell
dispatch contract instead of acquiring one-off expansion exceptions.

TIE is deliberately outside the initial pure-shell capability scope. Current
CalculiX TIE requires 3-D element faces, so a shell element selected for a
direct pure-shell formulation must not participate in a TIE; reject that
combination explicitly. In the later hybrid stage, membership in either side
of a TIE surface is an expansion trigger for shell elements in that surface.
Those elements are expanded before existing 3-D TIE face extraction runs,
while unrelated elements may remain on the direct-shell route. Both slave and
master shell-side participation must be included in the classification.

### Future composite representation fidelity

Composite representation is a separate choice from shell kinematics: selecting
S4/MITC4+, S6/MITC6, or S8/MITC8 must not implicitly select the laminate
fidelity. A future section/API design should allow multiple levels, with exact
keyword spelling and scope left open:

1. **User-supplied homogenized section:** accept effective section/material
   properties without retaining a ply stack. This is the lowest-input-cost
   route, but only preserves couplings represented by the supplied effective
   law.
2. **Computed equivalent laminate shell:** preprocess ply materials,
   orientations, and thicknesses into a section constitutive law (at least
   membrane, membrane-bending coupling, bending, and transverse-shear terms
   when required by the shell kinematics). The shell kernel uses the equivalent
   section law; retain the ply stack if layer-by-layer output is requested.
3. **Explicit expanded solid layers:** represent plies through the thickness
   with continuum layers when through-thickness/interlaminar fields or other
   solid-level behavior are required. This is a separate expanded/hybrid route,
   not a pure-shell realization.

The initial linear-elastic direct-shell composite target can use level 2 while
keeping level 3 for a later expanded/hybrid stage. Plain CLPT omits transverse
shear and is therefore not a universal equivalent law for the selected MITC
shells; choose a shear-deformable section law where needed. Nonlinear ply
response and damage would require layer-aware constitutive integration rather
than a fixed homogenized stiffness and remain outside the initial scope.

### Shell reference-surface offset

The existing `*SHELL SECTION, OFFSET=` is one section-level, dimensionless
offset for the shell/laminate as a whole, not one independent offset per ply.
The manual defines `OFFSET=0` as a reference surface at the shell mid-surface
and `OFFSET=0.5` as a reference surface at the top surface; the sign is with
respect to the element normal. In `gen3dfrom2d.f`, the expanded top and bottom
coordinates are generated from the total thickness and this shared offset.
For composites, cumulative ply thicknesses establish the layer interfaces and
the same section offset shifts the full stack.

The direct shell route must preserve this reference-surface semantics. A
preprocessed laminate law must place each ply at its cumulative through-
thickness coordinate relative to the selected reference surface and retain
the induced membrane/bending coupling; the offset cannot be represented only
by moving the midsurface geometry. The initial direct-shell target should
support a single section-level offset, including a face-referenced mesh such
as `OFFSET=+/-0.5`, with orientation/sign tests. Arbitrary per-ply offsets are
not part of the current `*SHELL SECTION, COMPOSITE` contract; model ply stacking
through the ordered layer thicknesses instead. Separate physical layer meshes
or independently offset layers belong to a different explicit layered/solid
representation.

Keep through-thickness integration independently configurable for section and
material response. Provide a higher-order in-plane rule as a verification
option and compare it with the 7-point default on flat, distorted, and curved
elements. Internal-force and tangent assembly must use consistent in-plane and
through-thickness quadrature so the tangent corresponds to the discretized
force. The initial linear-elastic implementation should also verify that its
stiffness and linear force operator agree.

### Initial CalculiX integration map (source-traced)

The initial source scan identifies several explicit legacy integration points.
The implementation must route existing S4/S6/S8 topologies by the section's
formulation option and retain their current route when it is omitted; it must
not register new US4/US6/US8 element labels.

- `src/calinput.f` dispatches `*SHELL SECTION` to `shellsections`.
  `src/shellsections.f` parses the section's `ELSET`, material, orientation,
  thickness, offset, and composite options, then stores material/orientation
  per element and layer (`ielmat` and `ielorien` are indexed by layer and
  element; thickness and offset are also retained in element/node-indexed
  storage). It currently has no formulation field or per-element formulation
  storage. Since formulation applies to an element rather than a material
  layer, the likely minimal addition is a persistent per-element identifier,
  initialized from the release's resolved default and overridden by explicit
  section values for every element reached by a shell section. A parser-local
  variable alone is insufficient: this value must
  survive through `calinput` and be available to routing/assembly and secondary
  consumers. Mixed topologies in one section/set must be checked explicitly
  when the option is present. The existing element-set membership checks offer
  a place to reject incompatible combinations, but the simple and composite
  paths differ.
  The composite path is explicitly restricted in `shellsections.f` to S6 and
  S8R. It stores each layer's material and orientation in `ielmat`/`ielorien`
  and thickness in `thicke`, and marks composite elements in `lakon(8)`. An
  explicit formulation must be stored once per element while retaining these
  layer fields. The initial capability contract must say which combinations
  are supported: S6/MITC6 can potentially consume the existing layered data,
  whereas S8/MITC8 is not currently accepted by the composite parser and
  S4/MITC4+ uses the section data of S3 (`mitc_shell_section`). Do not silently flatten or
  fall back for unsupported combinations.
- `src/elements.f` initially accepts S4, S6, S8 and their reduced variants as
  shell labels and assigns their input node counts. Before element assembly,
  `src/calinput.f` calls `gen3delem`; `src/gen3delem.f` rewrites native shell
  topology labels to continuum topologies (S4 to C3D8-family, S6 to C3D15,
  S8 to C3D20-family) and creates/uses the corresponding through-thickness
  nodes. `src/mafilldmss.f` then calls `e_c3d`, whose quadrature and shape
  dispatch see the rewritten continuum label. Therefore a formulation switch
  cannot rely on `lakon` still being `S4`, `S6`, or `S8` at the main mechanical
  element call. It needs persistent per-element origin-topology/formulation
  metadata (or a deliberately designed equivalent) and a documented adapter
  point that has access to the original midsurface connectivity and shell
  section data, whether it is placed before/during expansion or uses
  information explicitly preserved by that expansion. Passing the legacy
  expanded wedge/brick context to an MITC surface kernel without such an
  adapter would not provide the intended shell topology contract. `e_c3d_u`
  remains the user-element dispatcher for US3/US45, not the native shell
  route; no new user-element labels are intended. Implementation sequence:
  keep expansion for elements resolved to the expanded route; route explicitly
  selected non-expanded formulations to a direct pure-shell path before
  element topology rewrite; defer
  elementwise hybrid expansion policy until the pure-shell path and its solver
  contracts are validated.
  `gen3delem` is not only the topology rewrite: it first builds a per-node
  shell/beam expansion map used by `gen3dnor` and other preprocessing, then,
  when 2-D expansion is enabled, calls `gen3dfrom2d` and rewrites each eligible
  element's label/connectivity to a 3-D topology. The formulation-code
  convention is `ielform=0` for legacy expansion and positive values for
  direct formulations (`1` is MITC4+). The implementation now excludes
  selected native elements from that map and
  skips their expansion/relabel pass; legacy elements retain the existing
  preprocessing. This preserves the selected element's original `lakon`,
  `ipkon`, and midsurface `kon` connectivity in the preprocessing pass. The
  direct formulation is not yet dispatched by assembly, so this is not solver
  support. Further checks are still required for shared-node mixed meshes,
  shell/solid connections, surfaces, loads, and other consumers of expanded
  topology. Formulation and section compatibility must be resolved before
  this call, and the direct path must retain the original shell connectivity
  and associated per-element section/material/orientation references for
  later assembly.
- `src/Makefile.inc` lists existing US3 and US45 sources explicitly. New MITC
  formulation kernels may require build-list entries, but no new user-element
  dispatch labels are intended.
- US3 is a useful direct-shell reference, but not a native-formulation
  template. In `src/mafilldmss.f`, labels beginning with `U` are sent to
  `e_c3d_u`; `src/e_c3d_u.f` dispatches `US3` to `e_c3d_us3`. That kernel reads
  the original element connectivity directly from `kon(ipkon(nelem)+1:...)`
  and works with its three shell nodes, while the common assembly loop maps
  the resulting element matrix/vector through the nodal equation map. It
  demonstrates that a direct kernel can coexist with the standard assembly
  and nodal constraint machinery. However, US3 uses the user-element property
  path (`ielprop`/`prop`) and has its own label and validation rules; native
  S4/S6/S8 formulations need native section storage and dispatch, and must not
  be registered as new user elements. US3's procedure/material restrictions
  are also a model for explicit capability checks, not capabilities to inherit
  without review. For native routing, `mafilldmss` currently calls `e_c3d` for
  every non-`U` label, so it will need a separate formulation-aware branch (or
  an equivalent native adapter) before that call. Reuse the direct-kernel to
  common-assembly pattern only: do not route through `e_c3d_u`, use US3 labels,
  or use `ielprop`/user-section storage for native formulations. A native
  shell kernel can then return element operators using the original shell node
  count and the common
  six-DOF nodal ordering; the existing outer assembly maps these through
  `nactdof` and handles the standard SPC/MPC assembly cases. This is a plausible
  reuse boundary, but rotational DOF activation and all tie/MPC cases must be
  verified for native shell labels rather than assumed from US3. More
  importantly, `src/mastruct.c` currently activates mechanical DOFs for 3-D
  continuum labels and recognized `U` labels; an unexpanded native `S4/S6/S8`
  label falls through its element-type dispatch. The `U` route obtains node
  and DOF counts from fields encoded in the user label, which native shell
  labels do not provide. Therefore direct-shell support also needs a native
  formulation-aware branch in `mastruct.c` (or an equivalent native topology
  service) to activate the correct nodal DOFs and build the matrix sparsity
  structure from the shell node count. A `mafilldmss` branch by itself is not
  sufficient. This must use native formulation metadata, not encode the
  formulation in a user-element label.
- The ordinary `*BOUNDARY` input path in `src/boundarys.f` stores node/DOF
  constraints without shell-element-specific dispatch. `mastruct.c` then
  marks constrained DOFs in `nactdof`, and `mafilldmss.f` maps element
  operators through that same table, including its SPC/MPC assembly logic.
  This suggests boundary-condition syntax need not change for direct shells,
  but rotational constraints can only work after the native shell branch
  activates DOFs 4–6. Tie constraints are also represented through MPC
  machinery, but tied-surface node/face extraction and any dependencies on
  expanded shell surfaces remain a separate audit item; the generic MPC
  assembly path alone does not establish tie support. A source check of
  `src/gentiedmpc.f` confirms its face extraction dispatches on 3-D continuum
  labels and uses continuum face maps (`ifaceq`, `ifacew1`, `ifacew2`, etc.);
  it does not recognize unexpanded S4/S6/S8 labels. Thus ties involving a
  direct shell are outside the initial pure-shell capability scope; reject
  them explicitly rather than silently accepting a path that lacks shell-aware
  face extraction. Tie support is not a gate for the first direct-shell
  implementation. Preserving the existing expanded path for elements resolved
  to `EXPANDED` supports the existing 3-D TIE route; direct formulations are
  rejected when their shell elements participate in TIE. In the later hybrid
  phase, TIE-surface membership is the agreed expansion trigger for those
  shell elements, on either the slave or master side; this avoids requiring
  shell-aware face extraction in the initial pure-shell kernel.
- `src/dloads.f` has explicit US3 tests in distributed-load handling. Its
  shell branch recognizes native `S*` labels and US3, maps pressure loads to
  `P1` (and related labels), and maps `EDNOR1`–`EDNOR4` edge-normal loads to
  `P3`–`P6`, dividing the edge-load magnitude by the element section thickness
  before storing it. `e_c3d_us3.f` directly consumes `P1/P2` pressure entries;
  it does not visibly consume `P3`–`P6`, so US3 alone is not evidence that the
  EDNOR route works for a direct shell kernel. For native formulations, trace
  both parsing and consumption end to end, then implement the correct
  midsurface pressure/edge integration or reject unsupported load labels.
  Preserve the existing expanded-element load path for elements resolved to
  `EXPANDED`. US3 now integrates translational body acceleration with its
  consistent shell mass matrix; centrifugal acceleration is interpolated from
  the nodal positions, which is exact for the linear US3 triangle. US3 also
  includes the centrifugal-load stiffness in the tangent and assembles the
  Coriolis matrix separately for rotating steady-state and complex-frequency
  analyses. Focused gravity, centrifugal, perturbation, and analytical
  whirl-splitting regressions cover these paths. This does not establish
  edge-normal load coverage: although `dloads.f` maps `EDNOR1`–`EDNOR4` to
  `P3`–`P6`, `e_c3d_us3.f` does not visibly consume those entries. Continue to
  trace those routes end to end and implement the appropriate midsurface
  integration or reject unsupported labels for native formulations.
- `src/extrapolateshell.f` selects US3 and US45 result-recovery paths; new
  formulations need topology-appropriate integration-point storage and recovery.
- The main mechanical result path in `src/resultsmech.f` dispatches labels
  beginning with `U` to `resultsmech_u` and sends other active structural
  elements through continuum-oriented recovery. `resultsmech_u.f` then
  dispatches US3 to `resultsmech_us3`, which evaluates native shell kinematics
  from its original nodal connectivity and fills integration-point stress,
  strain, energy, and force/state outputs. An unexpanded native `S4/S6/S8`
  label therefore needs a formulation-aware result branch before the current
  continuum recovery path, plus topology-specific integration-point counts
  and output/restart state contracts. The user-element result route is a
  reference for returned quantities, not an appropriate native dispatch path.
- `src/mafillsmcs.f` explicitly excludes US3/US45 from cyclic-symmetry matrix
  assembly. Support or explicit rejection for each new element must be
  documented rather than inferred from the element kernel.
- Mass/dynamics is a separate capability gate. `e_c3d_us3.f` forms an element
  mass matrix (`us3_M`) when requested, but explicitly rejects Coriolis terms.
  Its “no second order” guard is not a Coriolis or generic dynamics check:
  `src/steps.f` sets `iperturb(1)=1` for `*STEP, PERTURBATION`, and the US3
  guard rejects stiffness assembly in that mode unless `buckling=1`. The
  buckling branch separately calls `us3_Kg`; it does not establish support for
  non-buckling prestressed modal stiffness. `NLGEOM=YES` sets a different
  perturbation flag, so it is not what this guard tests. The CalculiX manual
  documents the directly affected use case: a centrifugal static preload
  followed by a `*STEP, PERTURBATION` containing `*FREQUENCY` to include stress
  and deformation stiffness (the manual gives a turbine blade example). Thus
  US3's current guard appears to reject the stress-stiffened frequency stage
  needed for a rotating saw. The free-US3 modal tests use ordinary
  `*FREQUENCY` without `PERTURBATION`, so they exercise a different path; their separate higher-mode
  ARPACK issue is unrelated. Coriolis is a distinct later stage, documented as
  `*COMPLEX FREQUENCY,CORIOLIS`, and US3 explicitly rejects `coriolis=1`.
  This is a useful direct-shell example of procedure-specific limits, not a
  basis for assuming the same US3 limits apply to MITC. Support for ordinary
  linear modal analysis is not the same capability as prestressed,
  stress-stiffened modal analysis. The rotating-saw workflow is a desired
  future capability, but is not an urgent requirement for the initial
  small-displacement linear-elastic shell implementation. Coriolis/complex
  frequency is a separate, lower-priority extension. The initial capability
  matrix must state which mass and ordinary-modal paths are supported; later
  work must define how the shell kernels provide the consistent mass and
  prestress/deformation-stiffness contributions required by the rotating-saw
  workflow. In addition, `src/expand.c`
  calls `calcmass` for continuum element labels when computing element-set
  mass data; an unexpanded native shell label is not recognized by that helper
  today. Audit whether that path is required for supported procedures or must
  be extended/rejected separately.
- Restart persistence is part of formulation dispatch. `restartwrite.f`
  serializes `kon`, `ipkon`, `lakon`, and the existing per-element material and
  orientation arrays; `restartread.f` restores them. There is no formulation
  identifier in the restart stream today. Once added, the resolved per-element
  formulation (including the release default chosen for an omitted option)
  must be written and restored so a restart cannot change routing if a later
  release changes the default. The restart format/version and compatibility
  behavior for older restart files must be defined alongside that addition.

This is a starting list, not a complete compatibility audit. In particular,
the formulation is not yet available to secondary consumers that dispatch by
element label alone. Before enabling an element in production, trace element
label and DOF consumers for equation numbering, constraints/ties, all load
paths, mass/dynamics, buckling, contact, and output, and decide which
procedures must reject the new formulations. Also audit section serialization,
restart, composites, output integration-point counts, and any code path that
uses the native shell call outside `mafilldmss`. The current legacy shell
routines are not themselves a shared MITC API; the new API should be introduced
behind adapters and validated at each solver boundary.

## Development sequence

### Phase 0 — formulation and integration contract

- Specify the section-level `FORM` keyword and values (including
  `EXPANDED`), supported topology/formulation combinations, release-default
  behavior, routing behavior, and error handling.
- Transcribe and cross-check implementation-ready tying-point and quadrature
  tables for the selected MITC4+, improved MITC6, and MITC8 formulations.
- Audit the 2017 MITC4+ nonlinear extension and decide the initial supported
  analysis regime for each new element.
- Record node order, DOFs, geometry order, tying points, interpolation rules,
  quadrature, drilling treatment, and expected material/section scope.
- Audit where element labels, DOFs, loads, matrices, and results are consumed.
- Finalize a small API contract and an element capability matrix before adding
  formulation code.

### Phase 1 — shared API and MITC4+ vertical slice

- Implement only the shared helpers justified by the first target.
- Add one S4/MITC4+ linear-elastic topology adapter and formulation kernel as a
  vertical slice through section parsing, dispatch, assembly, and output, with
  a direct pure-shell route that bypasses `gen3delem` expansion; keep the
  default S4 route unchanged when `FORM` is omitted. The current
  explicit mixed-topology policy is limited to `FORM=MITC`: ordinary S4 uses
  MITC4+, ordinary S3 uses MITC3+, and other topologies stay expanded with a
  warning. This does not
  imply support for additional MITC element formulations.
- Keep the legacy US45 route separate until a deliberate compatibility or
  replacement decision is made.

### Phase 2 — MITC3+, MITC6, and MITC8

- Add S3/MITC3+, S6/MITC6, and S8/MITC8 through their own kernels and topology
  adapters while reusing only validated shared services; do not add new
  user-element labels. MITC3+ needs its two-rotation bubble condensation and
  its own assumed-shear interpolation; it is not an MITC4+ kernel on a triangle.
- Confirm mesh/node ordering, result recovery, integration-point storage, and
  supported analysis procedures for each element independently.

### Phase 3 — nonlinear mechanics

- Define the finite-rotation update, objective strain measures, internal-force
  map, and consistent tangent for each formulation before enabling nonlinear
  use.
- Validate rigid-body objectivity and tangent consistency separately for each
  element. Do not infer nonlinear support from linear tests.

## Initial verification gates

Each element should have independent tests for:

- rigid-body modes and zero-energy behaviour;
- the expected element rigid-body nullspace and absence of additional
  near-zero-energy modes, including distorted and curved S6/MITC6 geometries;
- constant membrane-strain patch and force balance;
- pure bending and section-result recovery;
- transverse-shear response and thin/thick thickness sensitivity;
- aspect-ratio and element-distortion sensitivity;
- drilling-stiffening challenge: on a flat isotropic element, constrain all
  drilling rotations to zero and prescribe an affine in-plane simple shear.
  Compare the reactions and energy with the physical membrane-only result and
  the analytically predicted Hughes–Brezzi contribution. For `v=gamma*x`,
  `u=0`, the spin is `gamma/2`; with zero drilling rotation the added energy
  should be `0.5*(G*t)*(gamma/2)^2*area` for isotropic plane stress. Repeat
  with drilling rotations free (they can match the constant spin) and on a
  warped/distorted element to check whether the constrained-rotation
  stiffening becomes materially significant. Pure uniaxial stretching has
  zero in-plane spin and is not, by itself, a useful drilling-stiffening
  challenge;
- mesh convergence against analytical or published quantities;
- finite-difference tangent checks against the implemented internal-force map.

For MITC6, repeat appropriate stiffness/response checks with the higher-order
in-plane verification rule to assess quadrature sensitivity; this comparison
does not redefine the 7-point project default.

Later nonlinear acceptance adds finite rigid rotations without spurious stress,
large-deflection benchmarks, follower loads, buckling where supported, and
convergence checks. Comparisons must account for topology and discretization;
coarse-mesh output from different formulations is not expected to match
component-by-component.

## References and relationship to the broader roadmap

The broader native-shell goals and integration risks are documented in
`docs/HYBRID_SHELLS_PROPOSAL.md`. Its review of MYSTRAN and Code_Aster provides
formulation and test-design leads, not a source-code reuse authorization. The
MITC family should be selected from documented formulations and verified with
CalculiX-specific tests.
