# CalculiX Enhanced

**CalculiX Enhanced** (`ccxe`) extends CalculiX with native shell
formulations, composite analysis, nonlinear diagnostics and direct output for
**ParaView**, its preferred graphical post-processing environment.

The fork emphasizes **rapid development and customization to the author's
engineering needs**, using AI-assisted development and maintenance. See
[About this project](#about-this-project) for the motivation and disclosure.

**Absolutely no warranty or guarantee.** This software is provided "as is",
without warranty, as set out in the [GNU GPL v2](LICENSE). There is no guarantee
of correctness, accuracy, convergence, safety or fitness for a particular
purpose. Users are responsible for independently verifying and validating
results and assessing suitability for their own applications.

It builds on Guido Dhondt's CalculiX CrunchiX and Carlo Monjaraz-Tec's
MultiSolver edition. Enhanced is a development distribution, not an official
release of either project. The product and default PR branch is `main`;
see [contributing](CONTRIBUTING.md) and [fork workflow](docs/FORK_WORKFLOW.md).

[![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](LICENSE)
[![Platform: Linux (x86_64, ARM64) | macOS | Windows](https://img.shields.io/badge/Platform-Linux%20x86__64%20%2F%20ARM64%20%7C%20macOS%20%7C%20Windows-brightgreen.svg)](#quick-start)
[![Solvers: MUMPS | Accelerate | PARDISO | SPOOLES](https://img.shields.io/badge/Solvers-MUMPS%20%7C%20Accelerate%20%7C%20PARDISO%20%7C%20SPOOLES-orange.svg)](#solver-backends)

## Highlights

- **Native S3 and S4 shells based on modern MITC research formulations.**
  MITC3+ triangles and MITC4+ quadrilaterals operate directly as shell elements,
  without expansion into solids. They support `NLGEOM`, eigenvalue buckling,
  orthotropic plies and composite layups.
- **Nonlinear US3 with isotropic J2 plasticity.** The separate US3 user-element
  formulation supports finite rotations and isotropic J2 elastoplastic response
  with through-thickness integration.
- **Nonlinear diagnostics.** Opt-in JSONL records expose Newton iterations,
  cutbacks and supported contact-site states for investigating difficult solves.
- **Explicit experimentation and compatibility controls.** `*EXPERIMENTAL`
  provides named opt-in settings; the separate `*COMPATIBILITY` card selects
  documented legacy behavior where a compatibility option is implemented.
- **More convenient rigid bodies.** Reference nodes expose translations and
  rotations directly. Rigid-body kinematics are automatically linearized when
  `NLGEOM` is off; finite-rotation kinematics are used when it is on, without
  silently enabling geometric nonlinearity.
- **Beam joints that carry moments.** B31/B32 beam nodes shared with native
  MITC shells, UBUSH bushings or U1 elements now transfer forces *and*
  moments, also with `NLGEOM`. `*DISTRIBUTING COUPLING` is now a six-DOF,
  RBE3-style coupling whose reference node can be the beam end itself, e.g. to
  attach a beam bolt to the bores of solid nuts without rigidizing them.
- **RBE3-style load application.** A force or moment on the reference node of
  a `*DISTRIBUTING COUPLING` is distributed over the coupling nodes like a
  Nastran RBE3, including the moment of an offset force. Unlike
  `*COUPLING` + `*DISTRIBUTING`, the reference node reports the mean
  translation and rotation, can be displacement-controlled, and can carry
  elements.
- **Composite failure criteria.** Evaluate Puck, Max Strain and Von Mises
  utilization independently on the same ply, with per-criterion results and a
  governing ply/criterion/mode envelope.
- **Native VTU/PVD export for ParaView.** The preferred graphical output path
  preserves element-local and ply-resolved results and includes shell thickness
  automatically, without an FRD conversion step for supported results.
  Circular B32 beams are shown as tubes with beam-theory stresses.
- **MUMPS by default on Linux and Windows.** Carlo's MultiSolver foundation
  provides the MUMPS backend and cross-platform build infrastructure; macOS
  defaults to Apple Accelerate. Thank you, Carlo!
- **Out-of-core MUMPS support.** Opt-in disk-backed factorization helps with
  memory-intensive solves; in-core remains the default.

## Contents

- [Shells and composites](#shells-and-composites)
- [Rigid-body constraints](#rigid-body-constraints)
- [Beam joints and distributing couplings](#beam-joints-and-distributing-couplings)
- [Nonlinear diagnostics](#nonlinear-diagnostics)
- [Experimental settings and compatibility](#experimental-settings-and-compatibility)
- [ParaView post-processing](#paraview-post-processing)
- [Quick start](#quick-start)
- [Solver backends](#solver-backends)
- [JSON export](#json-export)
- [Build system (CMake)](#build-system-cmake)
- [Verification](#verification)
- [Relationship to upstream CalculiX](#relationship-to-upstream-calculix)
- [Documentation](#documentation)
- [About this project](#about-this-project)
- [Attribution and license](#attribution-and-license)

## Shells and composites

Ordinary S3 and S4 elements can use the native **MITC3+** and **MITC4+**
formulations through `*SHELL SECTION,FORM=MITC` (or the explicit
`FORM=MITC3+` / `FORM=MITC4+` selectors). The implementations follow published
MITC formulations; the [architecture and formulation references](docs/MITC_SHELL_ARCHITECTURE.md)
describe the details. Capabilities include large-displacement/finite-rotation
analysis, modal and buckling analysis, material orientations, orthotropic
plies and layered composite sections.

**US3 is a distinct user-element formulation**, with its own nonlinear and
isotropic J2 plasticity path. Do not infer native S3/S4 plasticity support from
US3: the current native MITC material path is linear elastic, including in
`NLGEOM` analyses. Geometric nonlinearity and material nonlinearity are separate
capabilities.

Composite plies can carry multiple `*FAIL STRESS` criteria: **Puck**, **Max
Strain**, and **Von Mises**. `URALL` provides individual checks in text output;
VTU output provides per-criterion arrays and `URMAX` with the governing ply,
criterion and mode. These are utilization checks, not progressive damage or
element-deletion laws.

See the [shell regression and capability notes](test_NewLib/native_shells/README.md)
for tested cases and known limits, including US3 mode/tangent investigations
and restrictions on nonlinear thickness variation. Support does not imply
blanket validation of every material, load or analysis combination.

## Rigid-body constraints

`*RIGID BODY` supports solid and native MITC shell members, with six control
DOFs available at the reference node; the separate `ROT NODE` interface remains
available. Solid members contribute translations; native shell members also
tie their rotations. Expanded-shell and beam members are rejected; connect a
beam to a rigid body through a UBUSH on the reference node, or use a
rotational distributing coupling (see [beam joints](#beam-joints-and-distributing-couplings)).

When `NLGEOM` is off, the rigid-body equations use first-order kinematics;
when it is on, they use finite rotations. Adding a rigid body does **not**
automatically turn on `NLGEOM`. See the
[rigid-body regression notes](test_NewLib/native_shells/README.md#solid-and-native-shell-rigid-bodies).

## Beam joints and distributing couplings

B31/B32 beams (and expanded shells) are internally expanded into solids, so a
beam node normally has no rotational DOFs to share. In Enhanced, a beam or
expanded-shell node that also belongs to an element with genuine rotations —
a native MITC shell, a UBUSH bushing, a U1 beam or a US3 shell — gets a knot
whose rotations are exposed on the node's DOFs 4–6. The joint then transfers
forces and moments like a standard CalculiX knot (the expanded cross-section
is rigid at the node), in linear and `NLGEOM` analyses. Previously such nodes
were not connected (UBUSH joints were singular).

`*DISTRIBUTING COUPLING` couples **six DOFs by default** (`DOF=6`). Besides
the mean translation, the reference node follows the weighted least-squares
mean rotation of the coupling nodes (a linearized RBE3), including the
rotation of its offset from their centroid, so the position of the reference
node now matters. The reference node may be the end node of a beam:

```text
*ELEMENT,TYPE=DCOUP3D,ELSET=NUT1_DCOUP
9001,<beam end node>
*DISTRIBUTING COUPLING,ELSET=NUT1_DCOUP
NUT1_BORE_NODES,1.
```

`DOF=3` selects the translation-only coupling of CalculiX 2.24, in which the
reference node position is immaterial; it is also the default under
`*COMPATIBILITY` / `VERSION=2.24`, and an explicit `DOF=6` overrides that.
Use `DOF=3` for coupling nodes on a line or in a point (rejected with six
DOFs), and when other MPCs on the same few nodes leave no free dependent DOFs
(e.g. mean-rotation MPCs on the same four nodes). Such cyclically dependent
MPCs now stop the run with an error that names the DOF and recommends
`DOF=3`; stock CalculiX could repair the same zero coefficient endlessly and
never finish. Seven official test decks
that place the reference node arbitrarily or combine the coupling with
mean-rotation MPCs on the same nodes now state `DOF=3`.

Limits: the coupling equations are linear, valid for small rotations of the
coupled region (also inside an `NLGEOM` analysis); the coupling nodes must be
supported by the structure, since only their mean motion is constrained.
Unchanged from upstream: `*COUPLING` + `*DISTRIBUTING` only redistributes
concentrated loads applied at its reference node and creates no kinematic
connection, so it cannot attach elements.

### RBE3-style load application

The same coupling applies loads like a Nastran RBE3. A `*CLOAD` force **F** or
moment **M** on the reference node reaches coupling node *i* as

  **f**ᵢ = (wᵢ/W) **F** + wᵢ (**A**⁻¹ **M**\*) × **r**ᵢ,  **M**\* = **M** + **d** × **F**,

with the weights wᵢ, W = Σwᵢ, the offset **d** of the reference node from the
weighted centroid and **A** = Σ wᵢ(|**r**ᵢ|²**I** − **r**ᵢ**r**ᵢᵀ). Compared with
`*COUPLING` + `*DISTRIBUTING`, the reference node reports the mean translation
and rotation of the loaded nodes, a `*BOUNDARY` on it prescribes their mean
motion, and elements can be attached to it.

Points to observe: with `DOF=3` only forces are distributed and an offset
force loses its moment; the weights are entered per node (there
is no automatic area weighting from a surface yet); six DOFs of coupling nodes
become dependent and cannot also carry a `*BOUNDARY` or another MPC; every
coupling equation spans all coupling nodes, so very large node sets add a
dense matrix block; and the lever arms are the initial geometry. For uniform
weights on symmetric node sets the moment split equals that of an RBE3; with
other weightings it is the weighted least-squares rule, which is not checked
against Nastran.

A related correction: forces in MPCs whose dependent DOF is a rotation (user
equations on rotations, rigid-body reference nodes, the joints above) are now
kept in the internal-force vector and residual; previously they were dropped.
See the regressions [`run_beam_rotdof_joint_test.py`](test_NewLib/run_beam_rotdof_joint_test.py)
and [`run_distributing_coupling_dof_test.py`](test_NewLib/run_distributing_coupling_dof_test.py).

A pretension cut within a bolt of beam elements can pass on shear, bending and
torsion: `*PRE-TENSION SECTION, ELEMENT=..., NODE=..., CUT=TIED`. The default
`CUT=FREE` constrains the axial motion only, as in CCX.

## Nonlinear diagnostics

Enable recording in the input deck, before the analysis steps:

```text
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS=ON
```

The solver writes `<job>.nldiag.jsonl`, recording iteration and cutback context
and, for supported contact formulations, contact-site snapshots. Full Newton
vector capture is separately opt-in. Recording is off by default and is
designed not to change the numerical path or convergence decisions.

Diagnostics help investigate a solve; they do not establish its physical
validity or uniquely diagnose non-convergence. Unavailable quantities remain
`null`, not zero. See [NONLINEAR_DIAGNOSTICS.md](docs/NONLINEAR_DIAGNOSTICS.md)
for formulation coverage, counting semantics and record interpretation.

## Experimental settings and compatibility

`*EXPERIMENTAL` makes development settings explicit in the input deck, with
one `NAME=VALUE` setting per line. It covers diagnostic recording as well as
experimental solver controls. These are different kinds of settings:
diagnostic recording is observational, while controls such as Newton
relaxation or pressure-recovery scheduling **change the numerical path**.
Experimental names and semantics can change or be removed; they are not a
stable production interface or portable upstream CalculiX keywords.

The separate `*COMPATIBILITY` card provides version-scoped access to selected
legacy behavior. The currently supported setting is:

```text
*COMPATIBILITY
VERSION=2.24
```

This has two effects, independent of where the card appears in the deck:

- It restores the historical global contact pressure-check gate and pressure
  ratio scope. Enhanced normally excludes TIED pressure-overclosure
  interactions from that ratio while still checking eligible non-TIED contact
  interactions.
- `*DISTRIBUTING COUPLING` defaults to the translation-only `DOF=3` instead of
  `DOF=6`; an explicit `DOF=` on the card takes precedence.

The compatibility setting does **not** disable all Enhanced features, undo
every solver change, or guarantee numerical equivalence to stock 2.24.
Unsupported versions are rejected. See the
[compatibility and experimental-control notes](docs/NONLINEAR_DIAGNOSTICS.md#pressure-ratio-scope-with-tied-pressure-overclosure)
for exact behavior and defaults.

## ParaView post-processing

**ParaView is the recommended graphical post-processor for Enhanced.** Prefer
native VTU output over FRD conversion for the supported result fields. Inside
an analysis step, after its procedure card, request:

```text
*EL VTU
S,E,UR,URMAX
```

Open the generated `.pvd` collection in ParaView to load the numbered `.vtu`
frames. The exporter provides element-local results for supported shells and
solids, ply-resolved shell fields, utilization arrays, and automatic
`THICKNESS` reference metadata. Element-local points preserve section jumps
instead of averaging incompatible neighboring ply results. UBUSH connectors
and rigid-body spiders can be shown as lines; UBUSH does not supply stress or
strain results.

`PART` adds the integer cell data `part_id`: every `*ELEMENT` card is a part, numbered
from 1 in deck order. The field data `part_names` maps the numbers to `ELSET` names,
one string per part.

`CSTR` adds the contact pressure `CPRESS` and shear `CSHEAR1`, `CSHEAR2`, and
`CDIS` the opening `COPEN` and slip `CSLIP1`, `CSLIP2` (magnitude `CSLIP`), as in the `CONTACT` block
of the FRD file. Values exist on the slave surface only. All other nodes,
including the master surface, are NaN rather than zero.

Beams go to a separate `<job>_<set>_beams.pvd` collection: circular B32
elements as tubes, other beams as centre lines. The label `SBEAM` (or `S`)
adds stresses recovered with beam theory from the section forces, as the
global tensor `S` and `S_MISES`. Their accuracy is that of CalculiX's section
forces for expanded circular beams (bending moment several percent high even
with a fine mesh, torque up to about 10 %, transverse shear not reliable).
`*EL PRINT,...` with `SBEAM` lists the same values in local beam axes. See
[`run_sbeam_physics_test.py`](test_NewLib/run_sbeam_physics_test.py).

FRD and the legacy text outputs remain available for compatibility and results
not covered by the native exporter. VTU is the preferred visualization
workflow, **not an automatic replacement for every FRD output request**.
See [native-shell output tests and usage](test_NewLib/native_shells/README.md)
and the [`*EL VTU` manual entry](doc/CalculiX.tex).

## Quick start

Build the selected Enhanced branch directly with CMake; there is not yet a
published Enhanced installer or release. Carlo's inherited installer scripts
and remote URLs install his edition, not this product.

```bash
cmake -S . -B build/enhanced-dev -DCCX_SPOOLES_MT=OFF
cmake --build build/enhanced-dev --parallel
build/enhanced-dev/ccxe -v
```

On Windows use `ccxe.exe` and configure the MSYS2 UCRT64 C/Fortran
toolchain. The `CalculiX` build target and compatibility executable remain
available. Prerequisites are described in [INSTALL.md](INSTALL.md); product
identity settings and isolated installation are in [FORK_WORKFLOW.md](docs/FORK_WORKFLOW.md).

## Solver backends

### Linear equation solvers

| Backend | Linux | macOS (Apple Silicon) | Windows | Notes |
|:---|:---:|:---:|:---:|:---|
| **MUMPS 5.x** | System package (default) | Built from vendored source | MSYS2 package (default) | Recommended open-source solver. Performance depends on the BLAS library and on how MUMPS was built: METIS and OpenMP are recommended, ScaLAPACK is not needed (see [INSTALL.md](INSTALL.md#choosing-a-mumps-build)). |
| **Apple Accelerate** | - | System framework (default) | - | Native macOS sparse solver. |
| **Intel oneMKL PARDISO** | Optional | - | Optional | Requires Intel oneMKL. |
| **PaStiX 6** | Optional | - | - | Uses an installed PaStiX ([details](INSTALL.md#pastix)). |
| **SPOOLES 2.2** | System package | Built from vendored source | System package when available | Classic CalculiX solver, kept for compatibility. **Not recommended**: use MUMPS, Accelerate or PARDISO. Built multithreaded by default for speed; with more than one thread its results can differ from run to run ([details](INSTALL.md#spooles-and-multithreading)). |

Several backends can be compiled into one executable. A deck selects one explicitly with, for example, `*STATIC, SOLVER=MUMPS`; otherwise the build's default solver is used.

### Out-of-core MUMPS

For a MUMPS solve, enable disk-backed factorization with
`CCX_MUMPS_OUT_OF_CORE=1`:

```bash
CCX_MUMPS_OUT_OF_CORE=1 ./build/enhanced-dev/ccxe -i job
```

In PowerShell:

```powershell
$env:CCX_MUMPS_OUT_OF_CORE = "1"
.\build\enhanced-dev\ccxe.exe -i job
```

Leave the variable unset, or set it to `0`, for the default in-core mode.
Out-of-core factor storage uses disk space and can reduce factor-storage RAM
requirements, but still requires memory for other solver data and does not
guarantee that an otherwise memory-limited job will complete. Allow sufficient
scratch disk space and expect additional I/O cost. See
[the MUMPS interface notes](docs/CHANGES_VS_CCX.md#41-mumps-5x-backend-srcmumpsc-srcmumpsh).

### Eigenvalue solver

Modal, frequency and buckling analyses use [`arpack-ng`](https://github.com/opencollab/arpack-ng), the maintained successor of ARPACK, installed from the system package manager.

## JSON export

For scripted workflows, run Enhanced with `-j` (or set `CCX_JSON=1`) to write
`<job>.json` from supported print requests. This results exporter is separate
from nonlinear diagnostic JSONL. Abbreviated output of the test deck `tensor_ro_dry`:

```bash
ccxe -j tensor_ro_dry
```

```js
{
  "meta": { "jobname": "tensor_ro_dry", "solver": "SPOOLES", "success": true, ... },
  "steps": [{
    "step_number": 1, "type": "STATIC", "converged": true,
    "increments": [{
      "increment_number": 10, "step_time": 1.0,
      "node_sets": {
        "NALLN_U": {
          "field": "U", "nodes": [1, 2, 3, ...], "components": ["u1", "u2", "u3"],
          "values": [[0.0, 0.0, 0.0], [0.010, 0.0, 0.003], [0.028, -0.005, 0.003], ...]
        },
        "NALLN_RF": { "field": "RF", ... }
      },
      "element_sets": {
        "EALLE_S": {
          "field": "S", "components": ["sxx", "syy", "szz", "sxy", "syz", "szx"],
          "values": [{ "element": 1, "s": [1550.47, 895.85, 1201.44, 385.31, ...] }]
        }
      }
    }]
  }]
}
```

Reading it in Python takes three lines:

```python
import json
inc = json.load(open("tensor_ro_dry.json"))["steps"][0]["increments"][-1]
u = inc["node_sets"]["NALLN_U"]["values"]   # list of [u1, u2, u3] per node
```

The full schema and Julia/MATLAB examples are in [docs/JSON_EXPORT.md](docs/JSON_EXPORT.md).

## Build system (CMake)

This edition is built with a single top-level [`CMakeLists.txt`](CMakeLists.txt)
on all three platforms. Use it directly for Enhanced; the inherited installer
scripts still select Carlo's distribution:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

What the build does:

- **Reads the source list from upstream's `src/Makefile.inc`**, so new or removed CalculiX source files are picked up automatically after each upstream sync.
- **Selects solvers per platform** through `CCX_USE_MUMPS`, `CCX_USE_ACCELERATE`, `CCX_USE_PARDISO`, `CCX_USE_PASTIX` and `CCX_USE_SPOOLES`, and reports the enabled solvers and the default one at configure time.
- **Builds MUMPS and SPOOLES from pinned, checksum-verified source archives** on macOS, where no suitable system packages exist ([third_party/](third_party/)).
- **Chooses a BLAS/LAPACK library for the hardware** (`CCX_BLAS=AUTO`): Accelerate on Apple Silicon, AMD AOCL-BLIS on AMD Zen, OpenBLAS elsewhere, or oneMKL with PARDISO.

**Upstream CalculiX now has its own CMake build.** Since November 2026, Dr. Dhondt's CalculiX ships an official CMake build (`cmake/`, `CMakePresets.json`) with presets for GCC or Intel compilers, 32- or 64-bit integers, and the SPOOLES, PARDISO and PaStiX solvers. This is an important step for the CalculiX community. The build in this repository was developed independently and earlier, for a different scope (multiple solver backends, macOS and Windows). Both are kept in the tree: this edition's `CMakeLists.txt` is the supported build here, and upstream's `CMakeLists.txt` and `CMakePresets.json` ([cmake/upstream/](cmake/upstream/README.md)) and instructions ([doc/INSTALL_upstream.md](doc/INSTALL_upstream.md)) are preserved unchanged for reference.

All build options are listed in [INSTALL.md](INSTALL.md#3-building-with-cmake).

## Verification

Validation combines focused feature regressions with Dr. Dhondt's official
test suite (the decks in [`test/`](test/)). The inherited runner in
[`test_NewLib/`](test_NewLib/) compares results with his reference files and
checkers. CI records known differences in
[`ci_known_failures/`](test_NewLib/ci_known_failures/README.md); a focused local
test run is not equivalent to running the full suite on every platform/backend.

```bash
# Quick check: 20 decks
python3 test_NewLib/run_official_testsuite.py --custom-bin ./build/enhanced-dev/ccxe --limit 20

# Full suite
python3 test_NewLib/run_official_testsuite.py --custom-bin ./build/enhanced-dev/ccxe
```

Reports (Markdown, CSV, JSON) are written to `test_NewLib/testsuite_results/`.
Carlo's published benchmark results do not certify this fork. Full details
of the inherited runner are in [docs/VALIDATION.md](docs/VALIDATION.md).

## Benchmarks and verification reports

Carlo's benchmarks live in [CalculiX-CrunchiX-Benchmarks](https://github.com/carlomontec/CalculiX-CrunchiX-Benchmarks).
They cover his edition, not the additional Enhanced features. This repository
keeps code, build infrastructure and focused tests; report Enhanced validation
against its own source revision and build.

## Relationship to upstream CalculiX

This fork integrates Carlo's [MultiSolver edition](https://github.com/carlomontec/CalculiX-CrunchiX-MultiSolver),
which preserves the history of [Dhondtguido/CalculiX](https://github.com/Dhondtguido/CalculiX).
The inherited official baseline is `57a4e71` (ccx 2.24; see
[UPSTREAM_2.24.md](docs/UPSTREAM_2.24.md)). Tracking a newer vendor branch
does not imply it is integrated or validated. The product baseline and update
policy are in [FORK_WORKFLOW.md](docs/FORK_WORKFLOW.md); the inherited
[CHANGES_VS_CCX.md](docs/CHANGES_VS_CCX.md) describes the MultiSolver foundation,
not an exhaustive inventory of all subsequent Enhanced features.

The official decks and reference results live in `test/`, where Enhanced also
adds decks of its own; the test runner, tools and focused regressions live in
`test_NewLib/`. Where an Enhanced default changes the response of an official
deck, the deck
may state the legacy setting explicitly, with a comment (for example
`DOF=3` on seven `*DISTRIBUTING COUPLING` decks); its reference results are
not changed.

## Documentation

| Document | Content |
|:---|:---|
| [docs/FORK_WORKFLOW.md](docs/FORK_WORKFLOW.md) | Enhanced identity, vendor branches, integration policy and build provenance |
| [INSTALL.md](INSTALL.md) | Prerequisites, installers, CMake options, BLAS selection, troubleshooting |
| [docs/VALIDATION.md](docs/VALIDATION.md) | Running the official test suite and reading the results |
| [docs/JSON_EXPORT.md](docs/JSON_EXPORT.md) | JSON result export and schema |
| [test_NewLib/native_shells/README.md](test_NewLib/native_shells/README.md) | Shells, composites, failure criteria, rigid bodies, VTU output and focused tests |
| [docs/MITC_SHELL_ARCHITECTURE.md](docs/MITC_SHELL_ARCHITECTURE.md) | MITC formulation references, architecture and capability boundaries |
| [docs/NONLINEAR_DIAGNOSTICS.md](docs/NONLINEAR_DIAGNOSTICS.md) | Runtime diagnostics, contact-site data and interpretation |
| [docs/CHANGES_VS_CCX.md](docs/CHANGES_VS_CCX.md) | Inherited MultiSolver changes, MUMPS options and upstream synchronization log |
| [docs/MODERNIZATION.md](docs/MODERNIZATION.md) | Architecture and roadmap |
| [tools/syntax/README.md](tools/syntax/README.md) | Syntax highlighting of input decks (bat, VS Code) |
| [CalculiX-CrunchiX-Benchmarks](https://github.com/carlomontec/CalculiX-CrunchiX-Benchmarks) | Benchmark models, runner, results, verification reports and studies (separate repository) |
| [doc/](doc/) | Upstream CalculiX documentation (Dr. Dhondt) |

## About this project

This fork exists to make it practical to develop and adapt the solver quickly
to the author's engineering workflows, rather than wait for those needs to
align with another project's priorities or release schedule. Rapid iteration,
targeted experiments and customization are central motivations, while keeping
useful changes suitable for contribution back to Carlo or Dhondt where practical.

Enhanced maintains additional shell and diagnostic capabilities on top of
the MultiSolver infrastructure while keeping features portable for upstream
contribution. Branding and provenance changes are isolated from numerical
development; see [FORK_WORKFLOW.md](docs/FORK_WORKFLOW.md).

**AI disclosure:** AI tools are actively used to develop and maintain this
fork, including implementation, debugging, test development and documentation.
They help enable its pace of development and the breadth of customization.
The author remains responsible for engineering decisions, review and validation;
AI assistance is not a substitute for those responsibilities or evidence of
correctness. Validation claims must identify the tested revision, build,
cases and limitations rather than imply universal equivalence to upstream.

## Thanks

CalculiX Enhanced integrates fixes published in many CalculiX forks, and in pull
requests and issues of the upstream repository. Thank you to everyone who shares
their work!

Special mention goes to the
[patch collection of EastElectricSRL](https://github.com/EastElectricSRL/CalculiX/tree/patches),
which documents each problem with its cause, example decks and values from theory.

[Changes relative to CalculiX](docs/CHANGES_VS_CCX.md) lists the integrated fixes
with links to their sources.

## Attribution and license

CalculiX CrunchiX is free software under the GNU General Public License version 2 ([LICENSE](LICENSE)). CalculiX CrunchiX is written and maintained by Dr. Guido Dhondt; CalculiX GraphiX was created by Klaus Wittig. The MultiSolver edition is maintained by Dr. Carlo Monjaraz-Tec. CalculiX Enhanced is David Osterberg's fork of that work. Original copyright and license notices are retained.

- CalculiX: [calculix.de](https://www.calculix.de) and [dhondt.de](https://www.dhondt.de)
- Community: [CalculiX Discourse](https://calculix.discourse.group)
- Theory: G. Dhondt, *The Finite Element Method for Three-Dimensional Thermomechanical Applications*, Wiley, 2004.

The solver libraries keep their own licenses: MUMPS is distributed under CeCILL-C, SPOOLES 2.2 is public domain, and Intel oneMKL and Apple Accelerate are subject to their vendors' license terms.
