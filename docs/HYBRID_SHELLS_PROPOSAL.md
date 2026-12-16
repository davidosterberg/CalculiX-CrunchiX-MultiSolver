# CalculiX Native Shell Element Development

## Background and Motivation

CalculiX is a capable open-source finite element solver. However, shell elements implemented through expansion into 3D solids can increase degrees of freedom and computational cost, worsen conditioning for thin structures, and contribute to locking or accuracy problems. The expanded representation also complicates rotational degrees of freedom and shell-to-beam/solid connections, and does not naturally provide shell section forces and moments, conventional offsets, or composite laminates.

These limitations matter for industrial structures such as offshore structures, wind turbines, pressure vessels, and welded assemblies. The goal is a modern, robust native shell library while retaining solid expansion where it has physical or computational advantages.

## Development Basis

Develop on the [CalculiX-CrunchiX-MultiSolver fork](https://github.com/carlomontec/CalculiX-CrunchiX-MultiSolver), which provides a modernized build system, alternative sparse solvers, and verification infrastructure. Investigate the existing US3 implementation and its rotational degrees of freedom as a starting point, without presupposing its formulation.

## 1. Native Shell Element Library

Develop genuine shell elements whose structural formulations do not depend on solid expansion. Target these topologies:

| Element | Description |
| --- | --- |
| US3 | 3-node linear triangle |
| US4 | 4-node bilinear quadrilateral |
| US6 | 6-node quadratic triangle |
| US8 | 8-node quadratic quadrilateral |

Each element should provide six degrees of freedom per node (three translations and three rotations), with appropriate drilling-rotation treatment. Prefer established, documented formulations. Candidates include Reissner-Mindlin, MITC, Discrete Shear Gap (DSG), and assumed-strain formulations. Select based on accuracy, robustness, implementation complexity, and verification evidence.

## 2. Common Shell Element Infrastructure

Share infrastructure wherever mathematically appropriate: shell kinematics; finite-rotation handling; local coordinate systems; material and section integration; numerical integration; internal forces and tangent stiffness; stress, strain, section-force and section-moment recovery; mass and inertia; distributed and concentrated loads; offsets; and shell-to-solid coupling.

Element-specific code should primarily address shape functions, strain interpolation, integration schemes, locking prevention, and stabilization. Avoid four largely independent implementations.

## 3. Geometric Nonlinearity

Large displacements and rotations are core requirements. Support rigid-body rotations, membrane stiffening, geometric stiffness, nonlinear buckling and post-buckling, follower loads including pressure, and consistent internal forces and tangent stiffness. Evaluate a co-rotational formulation, particularly for metallic structures with small material strains but large structural motions, as well as alternatives. Address objectivity, consistent linearization, and robust Newton-Raphson convergence.

## 4. Selective Solid Expansion

Retain the existing shell-expansion infrastructure as a complementary formulation. Expand shell elements selectively into solids where advantageous, particularly at contact regions, while leaving other regions as native shells.

### Physical Motivation

Conventional shells generally neglect through-thickness normal stress and lack independent through-thickness compression degrees of freedom. These assumptions can be unsuitable near bolt pretension, washers, clamped interfaces, bearing loads, opposing-surface contact, and other strongly three-dimensional stress states. Solids can represent through-thickness stiffness and compression, 3D stress, Poisson expansion, and local contact-load distribution. Use the lowest-dimensional formulation that adequately represents local mechanics.

### Implementation

Initially select expansion during preprocessing, based on membership in defined potential contact surfaces rather than instantaneous contact status. Allow users to designate expansion regions, add neighbouring element layers, and disable or enforce expansion. Added layers allow local 3D stresses to decay before transition to shell kinematics. Keep model topology constant throughout analysis.

| Native shell | Expanded solid topology |
| --- | --- |
| US3 | C3D6 |
| US4 | C3D8 |
| US6 | C3D15 |
| US8 | C3D20 |

## 5. Shell-to-Solid Transition

Develop a robust transition ensuring displacement compatibility, correct force and bending-moment transfer, virtual-work conservation, suitable drilling-rotation and finite-rotation treatment, consistent tangent stiffness, and avoidance of artificial stiffness or overconstraint. Investigate existing MPC, nonlinear MPC, knot, and mean-rotation infrastructure. The transition should also connect native shells to explicitly modelled solids.

## 6. Contact

Frictional contact is a core requirement. Initially avoid a wholly new shell-specific contact algorithm; selective solid expansion should reuse CalculiX contact infrastructure. Demonstrate compatibility with relevant contact detection, projection, penalty and mortar formulations, friction, opening/closing, large sliding, and nonlinear convergence improvements. A native shell contact formulation using virtual surfaces derived from shell kinematics may be considered later.

## 7. Postprocessing

Provide physically meaningful shell output directly, not reconstructed from expanded-solid stresses. Target membrane forces (Nxx, Nyy, Nxy), bending moments (Mxx, Myy, Mxy), transverse shear forces (Qx, Qy), membrane strains, curvatures, top/bottom stresses, through-thickness integration-point stresses, and local element coordinate systems. Use established CalculiX output formats where possible and consider existing postprocessor compatibility.

## 8. Material and Section Capabilities

The initial implementation may be limited to isotropic linear elasticity, but the architecture should allow orthotropy, composite laminates, through-thickness integration, elastoplasticity and other material nonlinearities, variable thickness, offsets, and thermal loading.

## 9. Verification and Validation

Establish automated regression tests from the beginning. Verification shall include:

- **Element level:** rigid-body modes; membrane and bending patch tests; constant transverse shear; drilling behaviour; distortion sensitivity; shear/membrane locking; mesh convergence; thickness sensitivity.
- **Established benchmarks:** Scordelis-Lo roof; pinched cylinder; hemispherical shell; Raasch challenge; thin and thick plate bending.
- **Geometric nonlinearity:** rigid-body rotations without spurious stress; circular cantilever bending; large plate deflections; membrane stiffening; buckling/post-buckling; follower pressure.
- **Shell/solid transition:** pure membrane, bending and shear; combined loads; large rotations; force/moment equilibrium; transition-location sensitivity.
- **Contact:** frictionless and frictional sliding; opening/closing; large sliding; opposing surfaces; through-thickness compression; bolted/clamped assemblies; combined bending and contact.
- **Numerics:** compare analytical tangent stiffness with numerical differentiation of internal forces.

Compare with analytical solutions, published benchmarks, CalculiX solid and expanded-shell formulations, and commercial FEA where available. Measure performance, memory, accuracy, and nonlinear convergence.

## M0 Investigation Findings

### Native user-element path

`src/e_c3d_u.f` dispatches the existing native user elements to separate stiffness routines: US3 to `e_c3d_us3.f` and US45 to `e_c3d_us45.f`. The source comment identifies US45 as a flat four-node shell with five physical DOFs per node and artificial stiffness for the drilling rotation; it is not a six-DOF-per-node formulation. US3 reads six nodal components (`u,v,w,rx,ry,rz`) and combines a CS-DSG plate contribution with an ANDES membrane contribution. Both routines explicitly reject second-order static calculations and buckling in the inspected paths. This makes US3 the closer starting point for the six-DOF goal, but its linear-analysis limitations and formulation should be addressed before treating it as a base for large-rotation mechanics.

The native routines are integrated through the user-element dispatcher and result recovery (`resultsmech_us3.f`, `resultsmech_us45.f`, and `extrapolateshell.f`). Assembly has explicit recognition of the user element labels. Cyclic-symmetry matrix assembly currently skips these elements because rotational DOFs are not included in its cyclic equations (`mafillsmcs.f`). Thus, adding an element routine alone is insufficient: DOF activation, matrix assembly, loads, results, and analysis procedures need a coordinated audit.

### Standard shell expansion and coupling

`gen3delem.f` preprocesses 2D elements via `gen3dfrom2d.f`, then maps standard shell topologies to layered solid topologies: S3→C3D6, S4→C3D8I, S4R→C3D8R, S6→C3D15, S8→C3D20, and S8R→C3D20R. The expansion creates thickness nodes and constraints, and `fillknotmpc.f` constructs KNOT constraints from the expanded-node geometry. `gen3dconnect.f`, `gen3dboun.f`, `gen3dsurf.f`, and `gen3dmpc.f` then handle connections, boundary conditions, user surfaces, and MPCs against the generated topology. This is substantial reusable preprocessing infrastructure, but it currently runs as broad 2D-element expansion rather than selection by potential-contact membership. Selective expansion will need to decide which elements enter this path without breaking node/surface mappings or neighbouring connection rules.

Contact is parsed and configured independently in `contactpairs.f` (including node-to-surface and surface-to-surface/mortar choices). Existing shell contact tests such as `contact4*.inp` and `interface1.inp` are based on standard shell labels and the generated surface topology; retaining those surface mappings is a key compatibility requirement. Native US3/US45 contact compatibility is not established by this source review and needs a minimal runtime test.

The source trace sharpens an important boundary: the expansion invocation in `gen3delem.f` is guarded by standard 2D labels (`CP`, `S`, `M3`, `CA`), while US3/US45 are dispatched as `U` elements by `e_c3d_u.f`. `gen3dfrom2d.f` constructs the through-thickness nodes/topology and shell expansion MPC infrastructure for those standard labels; it is not automatically a route for selectively expanding the existing US3 user elements. Therefore, a hybrid native-shell/solid design needs an explicit preprocessing classification and element-label/mapping plan, not just a contact-surface flag added to the current loop. Selection must be resolved before equation numbering and contact setup, and its generated surfaces, user-defined surfaces, ties, boundary conditions, loads, and node/element maps must remain consistent.

The US3/US45 labels are explicitly skipped in `mafillsmcs.f` cyclic-symmetry matrix assembly because rotational DOFs are not represented in those cyclic equations. This is a concrete example of analysis-procedure coverage being separate from element stiffness support. A native-shell acceptance matrix should audit every consumer of active DOFs and element topology (equation numbering, MPC/tie, loads, mass/dynamics, contact, cyclic symmetry, output, and nonlinear procedures), and mark unsupported combinations explicitly rather than assuming generic infrastructure handles rotations.

### Existing verification and first implementation

The test tree contains extensive standard-shell coverage (`shell*.inp`, `rot4.inp`, shell/beam and shell/solid connection cases, and contact cases). A native US3 benchmark exists as `lin_stat_twisted_beam.inp`, whose comments identify the DSG/assumed-natural-deviatoric-strain paper and provide mesh-convergence comparisons. The earlier search for US3 tests was too narrowly limited to the filename and element-label patterns; this benchmark is direct evidence of native US3 verification. A dedicated US45 input benchmark was not identified in the reviewed test set.

Recommended first implementation: first make a short capability/dispatch matrix and minimal runtime probes for US3/US45 (DOF activation, constraints, loads, output, dynamics, contact surface participation, and nonlinear-step rejection). Then establish a small shared native-shell interface and automated tests around the supported linear regime: rigid-body modes, membrane/bending patch behaviour, result recovery, and finite-difference tangent consistency; add explicit drilling-stabilization regression coverage if retaining US45. Do not select US45 as the US4 foundation solely because its topology matches: decide whether its artificial-drilling and flat-shell restrictions can be removed or whether a documented MITC4-family quadrilateral is a cleaner start. Keep a separate nonlinear/objectivity gate: large-rotation capability requires a defined rotational update and consistent internal-force/tangent path, not merely enabling the existing routines in a nonlinear step. For selective expansion, prototype a preprocessing selector with fixed topology and regression tests for generated surfaces/MPCs before connecting it to contact; the current standard-shell expansion path is reusable machinery, but it does not yet select native user shells by potential contact.

Executable linear probes in `test_NewLib/native_shells/` now cover US3, US45, and S4 DOF response, rigid motions, membrane patches, aspect-ratio and unit-invariance checks, and bending. US3 passes prescribed-field in-plane reaction checks, but the load-driven in-plane cantilever deflection error decreases from 44.0% at 8x2 to 17.6% at 16x4, 5.51% at 32x8, 1.70% at 64x16, and 0.66% at 128x32. This indicates convergence toward beam theory, but at much finer meshes than S4 (0.64% at 8x2). US45 has large membrane/scaling discrepancies and its in-plane cantilever reaction balance fails. A new out-of-plane cantilever end-moment check compares tip deflection with Euler-Bernoulli theory: at 8x2, relative errors are 2.56% (US3), 1.42% (US45), and 3.53% (S4); at 16x4 these improve to 1.68%, 1.30%, and 1.78%. These are linear small-deflection results, not evidence of finite-rotation objectivity or nonlinear tangent accuracy. The six-mode stiffness-spectrum test remains unresolved because the available free-element frequency route gave inconsistent/incomplete results; a verified stiffness-matrix extraction is still needed.

Five analogous US45 input probes are present in the same folder (transverse DOF, rotational DOF, membrane patch, infinitesimal out-of-plane rigid motion, and in-plane rigid rotation). All five complete on `build/nldiag-dev/CalculiX.exe` after their `*USER ELEMENT` declarations were corrected to 12 integration points (4 in-plane × 3 through-thickness); the earlier 4-point declarations under-allocated result storage and caused heap corruption. The smoke runner checks solver completion and nonempty `.dat` files, not analytical response values, so US45 mechanics acceptance remains incomplete. The `us4_xu` node-4 mapping was corrected to use node 4's motion and has now been rebuilt; the analogous rigid-motion reaction checks and analytical membrane-patch comparison still need to be established for US45. `extrapolateshell_us45.f` also loops over only two nodes despite US45 having four, which remains a result-recovery issue to investigate.

### Standard-shell tests as sources of test ideas

The existing standard-shell inputs are useful benchmark-design references, not direct drop-in tests for the native elements. Preserve their decks and references; create native-element tests separately when appropriate. A scan found no standard S4 input in `test/`; the available quadrilateral shell examples are predominantly S8/S8R. Many can still seed US45 tests: for planar meshes with suitable midside nodes, retain the corner-node connectivity and omit midside nodes to form Q4 elements, then check the resulting mesh quality and establish appropriate linear-element reference values. Curved or irregular S8 geometry may need remeshing or projection rather than simply discarding midside nodes.

- `lin_stat_twisted_beam.inp` is already a direct US3 DSG benchmark and should anchor initial US3 verification.
- `rot4.inp` is a cantilever with applied nodal moments and multiple steps. It is a useful idea for checking rotational DOF/load handling; its S8R mesh and loading must be adapted, and it is not by itself a large-rotation verification case.
- `shellnor.inp` exercises explicit shell-normal definitions. It is a candidate for orientation/normal handling once native element support for that input path is confirmed.
- `shell1.inp` combines nodal thickness variation, thermal gradient, and pressure on an S8R cantilever. It suggests later thickness/thermal/load verification, but is too capability-rich for an initial native-shell test.
- `shellbeam.inp` and `solidshell1.inp` / `solidshell2.inp` are references for shell-to-beam and shell-to-solid connection behaviour. They are especially relevant to later coupling verification, not isolated element validation.
- `crackIIcum.inp` and related `crackII*` inputs use S3 shells in a crack-propagation model. They show an existing linear-triangle shell use case, but the fracture/material/contact complexity makes them poor first element tests; simpler patch and bending tests should precede them.

For US45, prioritize extracting the simple physical question from a quadrilateral benchmark (for example, cantilever bending or nodal moment response), then derive or build a four-node mesh and define an independent reference quantity. Do not compare US45/US3 stresses or full output files directly against expanded S8 results as if the discretizations and formulations were equivalent.

### MYSTRAN shell implementation and validation review

Two read-only reference clones are available beside the CalculiX workspace: `C:\Users\davos\Tools\MYSTRANSolver` (solver source, branch `main`, commit `3a5913a9`) and `C:\Users\davos\Tools\MYSTRAN_Validation` (validation decks and scripts, branch `main`, commit `10b1387`). MYSTRAN's own README identifies the latter as its automated regression/validation suite; `Build_Test_Cases` in the solver repository is only a build smoke-test subset. The validation harness compares selected F06 values to analytical/published references or performs bulk F06 comparisons, which is a useful model for automated native-shell regression tests.

MYSTRAN dispatches QUAD4 to its MITC4 routine when `PARAM,QUAD4TYP` selects `MITC4` or `MITC4+` (`Source/EMG/EMG1/EMG.f90`). `Source/EMG/EMG4/MITC4.f90` assembles mass, thermal load, stress-recovery, linear-stiffness, pressure, and differential-stiffness outputs through an option interface; `MITC4_B.f90` builds the strain-displacement matrix and documents the Dvorkin-Bathe MITC4 and Ko-Lee-Bathe MITC4+ tying/interpolation. The implementation separates membrane, bending, and transverse-shear contributions, uses local/covariant bases, and performs through-thickness Gauss integration. MITC4+ adds assumed membrane-strain interpolation. MITC8 is also present. The top-level README characterizes MYSTRAN as a linear-analysis program, so these routines do not address our large-rotation, nonlinear-contact requirements. Treat the code as a formulation/architecture reference; do not copy code without a separate license and compatibility review.

The validation suite offers particularly relevant benchmark patterns:

- `cases_mitc4+_membrane.txt`: analytical beam-reference cantilever convergence over increasing meshes/aspect ratios; single-element pure in-plane bending over aspect ratios; a distorted-element MacNeal-Harder membrane patch test. Its comments explicitly use tolerances to distinguish discretization error from parasitic-shear locking.
- `cases_vic.txt` around the MITC4+ entries: flat and twisted quadrilateral response, thick-shell response, hemisphere-with-cutout mesh convergence, spatial isotropy, and membrane/bending separation. These provide useful Q4 benchmark ideas; hemisphere convergence is a later curved-shell test.
- `warped_quad4_rigid_rotation_k6rot.bdf`: a warped QUAD4 prescribed small rigid-body motion, checking whether the unconstrained node follows the rigid motion while a drilling spring is present. This is a linearized rigid-motion/drilling diagnostic, not a finite-rotation test.
- `shell_strain_curvature_mitc4+.bdf` and the associated validation entries: membrane/bending strain and curvature recovery checks.
- `cases_mitc4+_pcomp_pshell.txt`: broader later-stage checks for thermal gradients, offsets, buckling, laminate/PSHELL coupling, and force recovery. Some advanced material paths exceed the initial isotropic-elastic scope and need not be adopted early.

Recommended use for M1: take the *test design* (quantities, analytic references, mesh sequences, distortion/aspect-ratio variations) rather than transplanting Nastran decks or expecting MYSTRAN/CalculiX outputs to match exactly. Prioritize a simple Q4 cantilever, membrane patch, aspect-ratio/locking sequence, and explicit rigid-body/drilling checks; pair them with the existing US3 twisted-beam reference and US3-specific patch/bending tests. MYSTRAN's linear tests are valuable evidence for element verification, but separate future tests must establish finite-rotation objectivity, nonlinear tangent consistency, coupling, and frictional contact.

### Code_Aster shell implementation and test review

The Code_Aster source is cloned at `C:\Users\davos\Tools\code_aster_src` (shallow clone of `main`). Its README says most source and test cases are in this repository, with some proprietary-data cases separated. The `astest` command files commonly embed checks with `TEST_RESU`, making the test intent, loading, model choice, and reference values inspectable alongside each case.

The source shows several distinct shell/plate families, rather than one universal shell routine:

- **DKT/DKQ** use discrete Kirchhoff triangular/quadrilateral plate kinematics; **DST/DSQ** and **Q4G** provide other plate formulations. `catalo/cataelem/Elements/meca_dkt.py` declares six nodal components and generalized membrane, curvature, and shear quantities. `bibfor/plate/dktnli.F90` evaluates the nonlinear DKT response, calls triangle/quad-specific strain operators, integrates through section layers, and forms the tangent; `dktbnl.F90` and `dkqbnl.F90` supply nonlinear membrane terms. The routine explicitly branches on `GROT_GDEP` and computes quadratic membrane strain contributions. This is relevant evidence that a shell formulation's linear and geometric-nonlinear paths can be organized around shared kinematics plus separate element-specific operators.
- **COQUE_3D** is a higher-order shell family with QUAD9/TRIA7 interpolation (`meca_coque_3d.py`). Its catalog splits six displacement/rotation DOFs onto primary nodes and rotations onto additional nodes; an option comment identifies a fictitious rotation about the normal. It is not a direct US4/US3 target, but is relevant for drilling treatment, higher-order output, and coupling architecture.
- **PLAQ_MITC** is a Reissner-Mindlin/MITC plate family with QUAD9 and TRIA6 variants (`meca_plaq_mitc.py`). It offers another formulation comparison, though these catalog elements are not the same topology as US4/US3.

Useful test leads include:

- `pynl04a.comm` and `pynl04b.comm`: paired single-element DKT and COQUE_3D cases comparing linear response with `STAT_NON_LINE` under `GROT_GDEP`. This is a particularly useful pattern for separating linear element checks from geometric-nonlinear response checks.
- `hsls01a.comm`: same thin plate under a through-thickness thermal gradient with mixed DKT/DST/Q4G triangular and quadrilateral regions, using analytic reaction references. This suggests cross-formulation and thermal-curvature checks.
- `hsls01b.comm`: related higher-order COQUE_3D variant using converted QUAD9/TRIA7 meshes.
- `sdls03a.comm`, `sdls03b.comm`, and `hsls01*`: comparative DKT/DST/Q4G/COQUE_3D plate studies; inspect their `TEST_RESU` blocks for convergence and response quantities before selecting individual cases.
- `cont001a.comm` / `cont001c.comm`: use a DKT model while exercising mortar contact-zone definition and geometric pairing. These are useful integration leads, but the inspected case primarily tests contact configuration/pairing and should not be presented as a frictional shell-contact verification without confirming a nonlinear solve and friction law.
- `sslp304d.comm`: explicitly labels a COQUE_3D `GROT_GDEP` case and is a lead for a more substantive geometrically nonlinear shell benchmark.

For our architecture, the strongest takeaway is separation of element catalog/DOF metadata, element kinematics and tangent kernels, shared shell section/result quantities, and the nonlinear solver option interface. The strongest test-suite takeaway is to maintain paired linear/nonlinear cases with analytical or cross-formulation checks and explicit caveats on what each case exercises. Code_Aster's GPL-3.0-or-later license is distinct from MYSTRAN's MIT-licensed MITC source; this review is architectural and does not imply code reuse.

### Required US3/US45 element regression suite

The following six tests are the required common linear-element acceptance suite for **both US3 and US45**. Use geometrically matched meshes/material/section properties where topology permits, but calculate references for each discretization rather than demanding identical coarse-mesh answers.

| Test | Setup and acceptance quantity |
| --- | --- |
| In-plane rigid-body rotation | Prescribe an infinitesimal rigid rotation about the shell normal, with compatible nodal translations and nodal rotations. Verify negligible internal force/reaction and zero strain energy to scaled numerical tolerance. This tests the linearized rigid mode; finite-angle objectivity is a separate nonlinear requirement. |
| Constant membrane-strain patch | Prescribe affine in-plane displacements on a patch; compare nodal force/resultants with the analytical constant-strain plane-stress solution. Include a multi-element patch so shared-node assembly is tested, not only one-element integration. |
| Pure in-plane bending | Use a multi-element patch and a polynomial displacement field producing the chosen in-plane bending state; check the analytical strain/resultant distribution and force/moment balance. State the field and reference derivation in the deck comments. |
| Element aspect-ratio sensitivity | Repeat the same physical patch/benchmark over a declared aspect-ratio sequence, holding the analytical problem fixed. Report normalized error and convergence; avoid treating a single distorted result as proof of robustness. |
| Unit invariance | Repeat a case under a consistent unit-system conversion (geometry/thickness, elastic modulus, and loads converted together). Compare dimensionless response, converted displacements, forces, rotations, and stresses within tolerances derived from output precision. |
| Element stiffness eigenvalues | For a free, nondegenerate single element, obtain the element stiffness spectrum using a verified matrix extraction or eigenproblem route. Require exactly six zero-energy rigid-body modes, with the remaining modes positive (within scale-aware tolerances). Document eigenvalue scaling and distinguish numerical near-zero eigenvalues from genuinely positive modes. |

The eigenvalue and in-plane-rotation checks intentionally constrain drilling stabilization: any stabilization must suppress spurious drilling mechanisms without penalizing physical rigid-body motion. US45 currently inserts a diagonal artificial drilling spring, so it must pass these checks as written or have its stabilization reformulated; do not lower the six-mode requirement to accommodate the current implementation. A direct element-matrix/eigenvalue test is preferable to inferring mode counts from a solver frequency listing, unless that frequency route is first verified to retain all zero modes.

The initial US3 tests in `test_NewLib/native_shells/` remain baseline probes and do not yet meet this full acceptance suite. The shared-node constant-strain patch is implemented for US3 (four triangles), US45 (two quadrilaterals), and S4 (two quadrilaterals), with all six nodal reactions checked against an analytical reference. US3 and S4 pass; US45 fails with a maximum nodal reaction component error of about 282.6. An aspect-ratio sweep at 1, 2, and 4 likewise passes for US3/S4 but fails for US45 (maximum reaction error about 457.1). A unit-invariance probe compares converted translations and forces between mm/MPa and m/Pa systems: US3/S4 pass, while US45 fails (maximum response mismatch about 29,116.2). That unit check does not yet compare stresses or rotational outputs. A piecewise-linear pure in-plane bending reaction test now passes for US3; US45 fails with maximum nodal-force error about 42.38, and S4 is just outside its current tight tolerance (error about 0.0332 against expected components of order 1), requiring reference/element follow-up. A free-element `*FREQUENCY` probe was investigated as a possible mode-count route but is not accepted: US3 reports an ARPACK `info=-9999` error and only four near-zero eigenvalues in the printed table, while US45 reports six near-zero values despite failing the independent in-plane rigid-rotation reaction check.

A direct tangent extraction was subsequently run by prescribing one DOF at a time and collecting all six nodal reactions with a high-precision FRD diagnostic executable. On an equilateral US3 triangle, the tangent is symmetric and all six analytical rigid-body vectors have residual below `1e-16` relative to the tangent norm. However, the orthogonal complement contains one additional zero-energy mode (11 remaining modes are positive), so US3 fails the exact-six-mode requirement. The extra mode has zero translations and zero rotation about the shell normal; it consists of rotations about the two in-plane axes (`R1`,`R2`), not a drilling mode. Tracing the mode through `us3_Bb` and `us3_Bs` shows that both operators annihilate it, including each of the three cell contributions to the smoothed shear. The same null intersection appears when the operator blocks are evaluated on right, scalene, and high-aspect-ratio triangles, so it is not an equilateral-mesh symmetry artifact. In the nine-DOF transverse subsystem (`w`, `R1`, `R2` at each node), US3 supplies three bending-strain rows and two smoothed-shear rows; these five constraints leave four zero modes, while only three correspond to physical rigid motions. This rank count explains the extra mechanism. It is hourglass-like in the broad sense of a spurious zero-energy mode, but it is not a classical reduced-integration hourglass mode: the apparent defect is underconstraint of the assumed bending/shear kinematics. A stabilization would need to add the missing independent constraint while preserving the three rigid modes; blindly penalizing the measured mode risks mesh-orientation and consistency errors, so no stiffness correction is proposed without a patch/convergence study. On a square US45, the complement is positive, but the rigid rotation about the shell normal has a residual of about `2.8e-5`; this is consistent with its artificial drilling stiffness, so US45 also fails. The stock FRD writer rounds the six-component reaction output too coarsely for this near-zero classification; the direct extraction must use the high-precision diagnostic output path.

Finite-angle tests are now distinguished from the infinitesimal motion checks. A 30-degree rigid-rotation trial under `NLGEOM=YES` is rejected by both US3 and US45 with `no second order calculation for this type of element`. Finite-angle objectivity and nonlinear tangent accuracy are therefore not yet assessable through the current user-element nonlinear route. These results establish repeatable US45 mechanics/scaling discrepancies beyond solver completion; US45's other probes also still lack analytical assertions.

## 10. Proposed Development Roadmap

### M0 - Investigation and Architecture

- Investigate US3, rotational DOF handling, shell expansion and MPC infrastructure, and contact/nonlinear solver interfaces.
- Evaluate candidate formulations and establish common architecture and verification strategy.

### M1 - Native Linear Shell Elements

- Establish common infrastructure; implement US4; evaluate integrating or refactoring US3; implement section forces/moments; establish fundamental verification tests. In free-free modal checks, require the physical rigid-body modes and no spurious modes in the frequency band of interest; if stabilization is used, demonstrate that its spurious modes remain above that band without materially shifting physical modes.

### M2 - Modal and Linear Buckling Analysis

- Make shell modal and linear eigenvalue-buckling analysis an early capability, not a late extension. Implement the required mass and geometric-stiffness paths and verify frequencies and buckling loads/modes against analytical and established benchmarks.
- Treat spurious zero/near-zero modes as an acceptance failure: they can clutter modal results and make stability eigenproblems singular or misleading. Keep physical rigid-body modes distinct from element mechanisms in both tests and result interpretation.

### M3 - Geometric Nonlinearity and Post-Buckling

- Implement finite rotations, nonlinear internal forces, and consistent tangent stiffness; verify large-displacement and large-rotation behaviour.
- Extend linear buckling benchmarks to imperfection-sensitive nonlinear collapse and post-buckling once the nonlinear shell path is validated.

### M4 - Selective Solid Expansion

- Implement selective expansion and shell-to-solid transition constraints; verify mixed shell/solid structures.

### M5 - Contact Integration

- Integrate existing contact formulations; verify friction and large sliding; demonstrate representative industrial assemblies.

### M6 - Higher-Order Shell Elements

- Implement US8 and US6; extend verification to quadratic elements and selective expansion.

### M7 - Extended Capabilities

- Add material nonlinearity, composites, dynamic analysis, and extended postprocessing.

## Development Philosophy

- Prefer established finite-element formulations and physical correctness over apparent convergence.
- Use consistent linearization where practical and make incremental, independently verifiable changes.
- Reuse CalculiX infrastructure where appropriate; preserve backward compatibility with existing element types.
- Avoid silent numerical approximations; document assumptions and limitations.
- Treat automated verification as a permanent part of the codebase.

## Long-Term Objective

Provide CalculiX with a robust, efficient, industrially relevant shell library for first- and second-order elements, geometric nonlinearity, and frictional contact. Combining modern sparse solvers, improved nonlinear contact convergence, genuine shells, selective solid expansion, robust coupling, and comprehensive verification should address important limitations for industrial analysis. The aim is a transparent, verifiable, maintainable open-source implementation—not simply reproducing commercial FEA capabilities.
