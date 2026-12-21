# MITC Native Shell Architecture

## Purpose and status

This note records the proposed architecture for a family of native CalculiX
shell elements based on the Mixed Interpolation of Tensorial Components
(MITC) approach. The intended family is:

| Target | Topology | Initial formulation target |
| --- | --- | --- |
| US4 | 4-node quadrilateral | MITC4+ |
| US6 | 6-node triangle | Improved MITC6 (Kim–Lee–Bathe, 2009) |
| US8 | 8-node serendipity quadrilateral | MITC8 |

The exact published variants, interpolation rules, and conventions must be
identified and documented before their implementation is treated as settled.
In particular, “MITC4+” must name a specific formulation, not just a generic
enhancement of MITC4. This document proposes software boundaries; it is not a
derivation or a claim that the three elements share identical kinematics.

The target shell interface is six degrees of freedom per node, with the
drilling-rotation treatment made explicit for each formulation. US3 remains a
separate existing element and is not to be silently converted into the MITC
family.

## Design principles

1. **Share stable mechanics and solver-facing services.** Common geometry,
   coordinate transforms, section/material integration, assembly conventions,
   mass handling, and result recovery should have one implementation where
   their mathematics and data contracts genuinely match.
2. **Keep assumed-strain kernels formulation-specific.** MITC4+, MITC6, and
   MITC8 have different interpolation spaces, tying points, and potentially
   different stabilization. Each must have an explicit kernel rather than
   being forced through one opaque generic strain routine.
3. **Separate element mathematics from CalculiX integration.** A thin adapter
   should translate CalculiX's existing element-call context into the common
   shell contract and return forces, matrices, and state. Element dispatch,
   DOF activation, loads, output, and procedure support remain explicit
   integration responsibilities.
4. **Build and verify in stages.** Establish the small-displacement linear
   formulation and tests before adding finite-rotation mechanics. A linear
   MITC tangent is not automatically a consistent geometrically nonlinear
   tangent.
5. **Do not copy reference implementations.** Published formulations and
   external code may inform equations and test design, but source reuse
   requires a separate license and compatibility review.

## Proposed software layers

### 1. CalculiX element adapters

Adapters will retain the solver-facing signatures and integrate with the
existing user-element dispatch. They are responsible for mapping element
labels, connectivity, material/section data, solution state, loads, and
analysis options to the shell API. They must reject unsupported combinations
clearly rather than silently falling back to another formulation.

The current dispatch in `src/e_c3d_u.f` and the existing US3/US45 routines are
useful integration references, not proof that all solver consumers already
support a new topology. Equation numbering, active DOFs, assembly, MPCs/ties,
loads, mass/dynamics, buckling, contact, and result recovery require a separate
coverage audit.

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

An initial external-subroutine API could be named `mitc_shell_eval`, with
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
- **MITC6:** The selected US6 candidate is the improved six-node triangular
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

The audit has not yet transcribed all tying-point coordinates/weight
expressions into implementation-ready tables or fully checked the 2017
MITC4+ nonlinear equations. Those are required before their respective
kernels are coded.

### Initial CalculiX integration map

The initial source scan identifies several explicit legacy integration points:

- `src/e_c3d_u.f` dispatches existing user-element routines, including US3
  and US45. A new adapter/dispatch path will be needed for each MITC topology.
- `src/Makefile.inc` lists `e_c3d_us3.f` and `e_c3d_us45.f` explicitly, so
  any new source files must be added to the build list.
- `src/dloads.f` has explicit US3 tests in distributed-load handling.
- `src/extrapolateshell.f` selects US3 and US45 result-recovery paths; the new
  elements need topology-appropriate integration-point storage and recovery.
- `src/mafillsmcs.f` explicitly excludes US3/US45 from cyclic-symmetry matrix
  assembly. Support or explicit rejection for each new element must be
  documented rather than inferred from the element kernel.

This is a starting list, not a complete compatibility audit. Before enabling
an element in production, trace element-label and DOF consumers for equation
numbering, constraints/ties, all load paths, mass/dynamics, buckling, contact,
and output. The current legacy shell routines are not themselves a shared
MITC API; the new API should be introduced behind adapters and validated at
each solver boundary.

## Development sequence

### Phase 0 — formulation and integration contract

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
- Add one MITC4+ linear-elastic adapter and its formulation kernel as a
  vertical slice through dispatch, assembly, and output.
- Keep the legacy US45 route separate until a deliberate compatibility or
  replacement decision is made.

### Phase 2 — MITC6 and MITC8

- Add each topology through its own kernel and adapter while reusing only
  validated shared services.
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
- constant membrane-strain patch and force balance;
- pure bending and section-result recovery;
- transverse-shear response and thin/thick thickness sensitivity;
- aspect-ratio and element-distortion sensitivity;
- mesh convergence against analytical or published quantities;
- finite-difference tangent checks against the implemented internal-force map.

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
