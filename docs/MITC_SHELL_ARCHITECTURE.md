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

### Native MITC3+ compatibility matrix

This matrix describes the current `FORM=MITC3+` implementation, not general
CalculiX support for these procedures with other element formulations. “Not
supported” means the native element path rejects the request or lacks the
required matrix/load contribution; it must not be inferred from input parsing
alone.

| Capability | MITC3+ status | Scope / reason |
| --- | --- | --- |
| Linear static | Supported | Small-displacement linear elastic response; isotropic material only. |
| Stress and strain output | Supported | Native section recovery at three triangle points and two faces; nodal output includes the S3-specific averaging path. |
| Section offset | Supported, constrained | Offset is included in stiffness and recovery. The current kernel requires a planar triangle and uniform positive nodal thickness. |
| Ordinary modal / `*FREQUENCY` | Supported | Requires positive density; uses consistent translational and in-plane rotary inertia (no drilling rotary inertia). |
| Prestressed / stress-stiffened modal analysis | Supported | Initial-stress stiffness is included for linear perturbation analysis; nonlinear preload analysis is not supported. |
| Linear buckling / `*BUCKLE` | Supported | Linear initial-stress stiffness is returned for the buckling eigenproblem. |
| Coriolis / complex-frequency rotation | Supported | Coriolis operator is assembled for rotating complex-frequency analysis; validated with a two-coordinate whirl-splitting probe. |
| Perturbation geometric stiffness (`iperturb(1/2)`) | Supported | Initial-stress stiffness is added for both perturbation flags, matching the MITC4+ path; a small-load `NLGEOM=YES` regression exercises the second-order tangent. |
| Large-rotation / materially nonlinear response | Not supported | The kernel remains linear elastic and is not qualified for large rotations or nonlinear material response. |
| `*DLOAD` / element distributed loads | Not supported | Structural pressure and edge distributed loads on S3 are rejected. Rotating `CENTRIF` loading for the Coriolis complex-frequency path is handled separately. |
| Body loads | Not supported | General body-force acceleration is rejected; rotating centrifugal terms are supported only in the Coriolis complex-frequency workflow. |
| Thermal coupling | Not supported | Thermal coupling is explicitly rejected. |
| Material orientation / anisotropy | Not supported | Only isotropic elastic material without a material orientation is accepted. |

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

### 3. Formulation-specific kernels

Each target provides its own explicitly named routines for:

- shape functions and derivatives for its topology;
- quadrature and interpolation of geometry and primary fields;
- membrane, bending, and transverse-shear strain operators;
- assumed tensorial strain construction and tying-point interpolation;
- drilling treatment and any stabilization or enhanced membrane modes;
- formulation-specific checks and state/result recovery.

Candidate routine families are `mitc4p_*`, `mitc6_*`, and `mitc8_*`. Names and
interfaces are provisional. A dispatch by formulation is acceptable; hidden
global state and shared mutable scratch storage are not.

## Draft evaluation contract

The API should express one element evaluation with normalized inputs and
outputs, independent of the legacy size and argument ordering of the
CalculiX-facing wrapper. Conceptually it needs:

**Inputs:** formulation identifier; reference geometry and nodal ordering;
current nodal translations/rotations and any required previous state; section
and material data; integration/analysis options; and state variables.

**Outputs:** element internal force/residual; tangent matrix; mass matrix when
requested; updated integration-point state; recoverable output quantities; and
an explicit status/error code.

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
  S4/MITC4+ has no existing composite-section path. Do not silently flatten or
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
