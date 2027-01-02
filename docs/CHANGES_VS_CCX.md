# Technical Reference: Architectural Modernization and Changes vs Upstream CalculiX CrunchiX (CCX)

**Author**: Dr. Carlo Monjaraz-Tec  
**Base Project**: CalculiX CrunchiX (CCX) by Dr. Guido Dhondt  
**Upstream base**: ccx 2.24 (upstream commit `57a4e71`, tag `ccx-2.24-upstream`; see [UPSTREAM_2.24.md](UPSTREAM_2.24.md))  
**Project**: CalculiX CrunchiX Multi-Solver Edition  

---

## 1. Executive Summary & Design Philosophy

CalculiX CrunchiX (CCX) is an established, open-source three-dimensional structural and thermomechanical finite-element solver developed by Dr. Guido Dhondt. Over more than two decades, CCX has accumulated over 470,000 lines of highly specialized, robust Fortran 77 and C code implementing comprehensive element libraries, non-linear kinematic formulations, material constitutive models (UMATs), contact algorithms (penalty and mortar), and multi-physics coupling.

The objective of the **CalculiX CrunchiX Multi-Solver Edition** is not to rewrite or replace Dr. Dhondt's underlying finite element formulations, but to modernize the surrounding software architecture, build infrastructure, linear algebra backends, and scientific data interoperability.

### Guiding Principles

1. **Strict Core Physics Preservation**:
   - 100% mathematical fidelity to Dr. Dhondt's element stiffness assemblies, shape functions, numerical integration schemes, non-linear Newton-Raphson solvers, and material routines.
   - All input deck syntax (`.inp`), macro formats, user subroutines, and legacy output files (`.dat`, `.frd`, `.cvg`) remain fully backward-compatible.

2. **First-Class Cross-Platform Portability**:
   - Provide seamless native builds across Linux (x86_64, aarch64), macOS (Apple Silicon arm64), and Windows (MSYS2 UCRT64 / MinGW-w64).
   - Modern target-based CMake build orchestration replacing platform-specific, hardcoded Makefiles.

3. **Modular Multi-Solver Architecture**:
   - Decouple the element formulation routines from the linear equation solver backends.
   - Support multiple state-of-the-art sparse direct solvers: **MUMPS 5.x**, **Apple Accelerate**, **Intel oneMKL PARDISO**, and legacy **SPOOLES 2.2**.

4. **Modern Eigenvalue Solver Integration**:
   - Upgrade the modal dynamics and buckling extraction engine from unmaintained 1996 ARPACK Fortran routines to community-maintained **`arpack-ng`**.

5. **Direct In-Memory Structured JSON Export**:
   - Provide high-throughput RFC 8259 JSON serialization directly from solver memory, enabling zero-overhead integration with Python, Julia, MATLAB, and optimization pipelines.

6. **Isolated and Automated Verification Framework**:
   - Maintain Dr. Dhondt's official 630+ verification test suite untouched in its upstream directory while providing a parallelized, sandboxed test harness (`test_NewLib`) that checks every deck against Dr. Dhondt's reference files and fails CI on any unexplained difference.

---

## 2. High-Level Comparison Matrix

| Architectural Feature | Upstream CalculiX CCX (Vanilla) | Multi-Solver Modernized CCX |
|:---|:---|:---|
| **Build System** | Makefiles (`Makefile_MT`) and, since 2.24, an official CMake build (Linux, CMake 3.28+, no install rules) | Target-based `CMakeLists.txt` (CMake 3.20+) with auto-discovery and CTest support |
| **Source Discovery** | Static listing in individual Makefiles | Automated parser of upstream `src/Makefile.inc` generating static `CalculiX_lib` |
| **Supported Platforms** | Primarily Linux x86_64; partial manual patches for Windows/macOS | Native out-of-the-box support for Linux (x86_64, ARM64), macOS (Apple Silicon), Windows |
| **Default Linear Solver** | SPOOLES 2.2 (developed in 1999) | MUMPS 5.x (Linux/Win) or Apple Accelerate (macOS); SPOOLES & PARDISO selectable |
| **macOS Solver Engine** | Emulated / unoptimized SPOOLES via Homebrew | Native Apple Accelerate Sparse Solver framework utilizing Apple Silicon hardware P-cores |
| **Eigenvalue Engine** | Vendored legacy ARPACK 96 source archive | System/packageable `arpack-ng` with standard CMake and pkg-config integration |
| **BLAS / LAPACK** | Often Netlib or statically hardcoded paths | Platform-adaptive: AMD AOCL-BLIS, OpenBLAS, Intel oneMKL, or Apple Accelerate |
| **Stack Size Management** | Default system thread stack (frequent crash on macOS with large models) | Embedded 256 MB stack configuration (`-Wl,-stack_size,0x10000000`) on macOS |
| **Data Export** | Fixed-width ASCII `.dat` and binary/ASCII `.frd` | Full `.dat` and `.frd` preserved + direct in-memory RFC 8259 JSON export (`-j` / `--json`) |
| **Test Verification** | Manual sequential shell/Perl scripts modifying working directory in-place | Sandboxed parallel runner (`test_NewLib`), process isolation, Dhondt's reference files and checkers, CI gate with listed known differences |
| **Repository Separation** | Single monolithic tree | Upstream `test/` directory strictly untouched; modernized tooling isolated in `test_NewLib/` |

---

## 3. Build System & Compilation Infrastructure

### 3.1 Migration to Target-Based Modern CMake

Upstream CCX historically required users to edit static Makefiles (e.g. `Makefile_MT`) to set paths for SPOOLES, ARPACK, and BLAS. This was brittle across different Linux distributions and prevented clean cross-platform compilation.

The modernized build system (`CMakeLists.txt`) establishes:

- **Target Encapsulation**: A core static library (`CalculiX_lib`) compiles all Fortran and C routines extracted directly from `src/Makefile.inc`. The final executable (`CalculiX`) links against `CalculiX_lib` and selected solver libraries.
- **CLI Alias**: Automatically creates the standard modernized alias `ccx` alongside `CalculiX`.
- **Compiler Compatibility Flags**: Automatically passes `-fallow-argument-mismatch` and `-cpp` to modern GCC/GFortran (versions 10 through 14+) to allow legacy Fortran 77 parameter passing without compiler rejections.
- **macOS Apple Silicon Hardening**:
  - Dynamically queries Xcode SDK paths via `xcrun --show-sdk-path` to link correctly against `libSystem`.
  - Embeds a 256 MB executable stack size (`-Wl,-stack_size,0x10000000`) to eliminate stack overflow crashes during deep recursive contact searching (mortar and node-to-face) and complex material plasticity subroutines.

### 3.2 Platform-Adaptive BLAS/LAPACK Discovery

Rather than forcing a single BLAS implementation, CMake provides prioritized hardware detection (`-DCCX_BLAS=AUTO`):

1. **AMD Zen Architectures (Ryzen / EPYC / Threadripper)**: Detects `AuthenticAMD` via `/proc/cpuinfo` or environment and prioritizes AMD Optimizing CPU Libraries (**AOCL-BLIS** and **libflame**).
2. **Open-Source General High-Performance**: Discovers **OpenBLAS** with full multi-threading support.
3. **Intel Platforms**: Discovers **Intel oneMKL** runtime (`mkl_rt`).
4. **macOS**: Links native **Apple Accelerate Framework** for vector and matrix operations.

### 3.3 Pinned Vendoring for Self-Contained Builds

To solve the historical problem where macOS users could not install legacy SPOOLES or MUMPS via Homebrew, the repository provides pinned source archives in `third_party/`:
- `third_party/mumps/MUMPS_5.9.1.tar.gz`
- `third_party/spooles/SPOOLES_2.2.tar.gz`

When building on macOS with `-DCCX_MUMPS_VENDORED=ON` or `-DCCX_SPOOLES_VENDORED=ON`, CMake unpacks, builds, and links these archives at configure time without requiring system modifications.

---

## 4. Multi-Solver Architecture & Backend Abstraction

Upstream CCX contained hardcoded calls to SPOOLES within its solving routines, with partial hooks for PARDISO. The modernized architecture provides a clean abstraction layer where each solver backend exposes consistent factorization, solve, and cleanup functions.

```
                  +-----------------------------------------+
                  |         CalculiX Core Mechanics         |
                  | (nonlingeo.c / linstatic.c / arpack.c)   |
                  +-----------------------------------------+
                                       |
                 [isolver selection via Deck or CLI Defaults]
                                       |
        +------------------+-----------+-----------+------------------+
        |                  |                       |                  |
        v                  v                       v                  v
+---------------+  +---------------+       +---------------+  +---------------+
|  SPOOLES 2.2  |  |   MUMPS 5.x   |       |   Accelerate  |  | oneMKL PARDISO|
| (Legacy Base) |  |  (Open Source)|       | (Apple macOS) |  | (Intel Linux) |
|  isolver = 0  |  |  isolver = 9  |       | isolver = 11  |  |  isolver = 7  |
+---------------+  +---------------+       +---------------+  +---------------+
```

### 4.1 MUMPS 5.x Backend (`src/mumps.c`, `src/mumps.h`)

- **Role**: Primary recommended open-source multi-threaded direct solver on Linux and Windows.
- **Implementation**:
  - Encapsulates `DMUMPS_STRUC_C` state.
  - Automatically converts CCX column-compressed storage (CCS) into MUMPS 1-based coordinate triplet format (`irn`, `jcn`, `a`).
  - Supports both symmetric (`SYM=2`, positive definite / indefinite) and unsymmetric (`SYM=0`) matrices.
  - Respects `OMP_NUM_THREADS` and `CCX_NPROC_EQUATION_SOLVER`.
  - Out-of-core factorization is opt-in via `CCX_MUMPS_OUT_OF_CORE=1` (sets MUMPS `ICNTL(22)=1`); the default remains in-core. MUMPS writes factor data to disk when enabled, so ensure the run directory's drive has sufficient free space. Set the variable to `0` or leave it unset to use in-core factorization.
  - A MUMPS `INFOG(1) = -13` workspace-allocation error prints a hint to retry with `CCX_MUMPS_OUT_OF_CORE=1`; this is an option to try, not a diagnosis of the underlying resource limit.
  - In nonlinear analyses the MUMPS analysis (ordering and symbolic factorization, mostly single-threaded) is kept between iterations and used again while the sparsity pattern is unchanged; the factors and the matrix are still released after every solve. For face-to-face penalty contact the pattern is constant during an increment. The analysis is renewed if the factorization fails or needs over 10 % more operations than after the last analysis. Needs MUMPS 5.6 or newer; with older versions, or with `CCX_MUMPS_KEEP_ANALYSIS=0`, every solve does its own analysis.
  - Cross-step reuse of an unchanged MUMPS numeric factorization is opt-in via `CCX_MUMPS_REUSE_FACTOR=1`; the default is off. When enabled, CalculiX retains the MUMPS factors plus an in-memory snapshot of the assembled matrix between steps and skips symbolic and numerical factorization when the complete assembled matrix and its pattern are byte-for-byte unchanged (for example, multiple linear load cases with identical stiffness). This can speed up multi-step linear runs but uses extra memory; leave the variable unset or set it to `0` to keep the previous behavior of releasing MUMPS resources after every solve.
  - On Linux, links cleanly against `libmumps-seq-dev` (bundled with `mpiseq` stubs), avoiding MPI daemon prerequisites. Whether the factorization itself uses OpenMP depends on how the library was built (see [INSTALL.md](../INSTALL.md#choosing-a-mumps-build)).
- **Card Selection**: `*STATIC, SOLVER=MUMPS` or `*FREQUENCY, SOLVER=MUMPS`.

### 4.2 Apple Accelerate Sparse Solver Backend (`src/accelerate_solver.c`)

- **Role**: High-performance native direct solver for Apple Silicon (M1/M2/M3/M4) macOS systems.
- **Implementation**:
  - Leverages Apple's native `SparseSolve` and `SparseOpaqueFactorization_Double` APIs.
  - Symmetric systems: Cholesky factorization (`SparseFactor(SparseFactorizationCholesky, ...)`).
  - Unsymmetric systems: QR / LU factorization (`SparseFactor(SparseFactorizationQR, ...)`).
  - **Hardware P-Core Affinity**: To eliminate severe multi-threading latency caused by threads spilling onto low-clocked Efficiency cores (E-cores), the backend queries hardware performance levels via `sysctlbyname("hw.perflevel0.logicalcpu", ...)` and caps worker threads to physical Performance cores (P-cores).
  - Automatically exports `VECLIB_MAXIMUM_THREADS` dynamically.
- **Card Selection**: `*STATIC, SOLVER=ACCELERATE` or `*FREQUENCY, SOLVER=ACCELERATE`.

### 4.3 Intel oneMKL PARDISO Backend (`src/pardiso.c`)

- **Role**: Shared-memory multi-threaded direct sparse solver for x86_64 HPC Linux and Windows environments.
- **Implementation**:
  - Full support for 32-bit (`MKL_LP64`) and 64-bit integer (`MKL_ILP64`) interfaces.
  - Configures `iparm[1] = 2` (METIS nested dissection ordering) to avoid parallel ordering instabilities in modern oneAPI MKL releases.
- **Card Selection**: `*STATIC, SOLVER=PARDISO`.

### 4.4 Unified Keyword Parsing (`src/statics.f`, `src/frequencys.f`, `src/buckles.f`)

The keyword parsing subroutines in Fortran 77 have been cleanly extended to parse `SOLVER=...` across all relevant analysis steps:

```fortran
      if(solver(1:7).eq.'SPOOLES') then
         isolver=0
      elseif(solver(1:7).eq.'PARDISO') then
         isolver=7
      elseif(solver(1:6).eq.'PASTIX') then
         isolver=8
      elseif(solver(1:5).eq.'MUMPS') then
         isolver=9
      elseif(solver(1:10).eq.'ACCELERATE') then
         isolver=11
      endif
```

---

## 5. Eigenvalue Solver Modernization (`arpack-ng`)

### 5.1 Motivation
In upstream CCX, modal frequency analysis (`*FREQUENCY`) and buckling analysis (`*BUCKLE`) relied on legacy FORTRAN 77 ARPACK sources (circa 1996). These routines suffered from:
- Obsolete dummy-argument mismatches rejected by modern Fortran compilers.
- Unhandled 64-bit integer indexing issues on modern large models.
- Upstream abandonment (no security or bug fixes in over 20 years).

### 5.2 Implementation
- CCX now links against the actively maintained **`arpack-ng`** library via standard pkg-config or CMake library discovery (`libarpack2-dev`, `arpack`, `mingw-w64-arpack`).
- The shift-and-invert spectral transformation loop (`src/arpack.c`) has been fully integrated with the multi-solver architecture: MUMPS, Apple Accelerate, PARDISO, and SPOOLES can all serve as the linear factorization engine during Arnoldi iterations.
- Modal mass calculation and effective modal mass extraction (`json_export_modal_mass`) are captured directly in memory.

---

## 6. Direct In-Memory JSON Export (`-j` / `--json`)

### 6.1 Motivation
Scientific workflows in optimization, machine learning surrogate training, and automated verification frequently require programmatic access to FEA results. Previously, users had to parse fixed-width ASCII `.dat` files with brittle regular expressions.

### 6.2 Architecture (`src/json_export.c`, `src/json_export.h`)
- Implemented as a lightweight, memory-efficient C serialization module with dynamic buffering.
- Intercepts output at the end of each step and increment without altering `.dat` or `.frd` generation.
- **RFC 8259 Compliance**: Floating-point exceptions (`NaN`, `Inf`) are safely serialized as JSON `null` rather than generating invalid JSON syntax.
- **Activation**:
  - Command-line flag: `ccx -j <jobname>` or `ccx --json <jobname>`.
  - Environment variable: `export CCX_JSON=1`.

### 6.3 Structured JSON Schema
The resulting `<jobname>.json` provides:
1. **Metadata (`meta`)**: Solver backend name, thread count, exit code, total wall-clock execution time, and model statistics (total nodes, elements, equations).
2. **Analysis Steps (`steps`)**: Step type (`STATIC`, `FREQUENCY`, `BUCKLE`), convergence state, and time increments.
3. **Field Data**:
   - Displacements (`U`) and Reaction Forces (`RF`) organized by node set.
   - Stresses (`S`) and Strains (`E`) organized by element set.
   - Natural frequencies, generalized masses, participation factors, and effective mass fractions for modal dynamic extraction.
   - Buckling load factors.

---

## 6a. Memory figures in the log file

Always printed:

- the real number of nodes and elements next to the highest numbers;
- a hint with the approximate extra memory, if gaps in the element numbering
  can take 0.5 GB or more: all element fields are dimensioned by the highest
  element number;
- the memory MUMPS estimates before a factorization (again only if it grows by
  more than 5 %);
- the peak memory of the whole program, at the end.

Room for the expansion of shells (nodes, MPCs, SPCs) is only reserved for shells
which are expanded, not for S3 and S4 with `FORM=MITC` (`src/allocation.f`).

The lines are in the order in which they happen, also if the output goes to a
file: `printf` in the C sources is `ccx_printf` (`src/logprintf.c`), which first
writes what Fortran has buffered.

The following adds a table at the end, and when a memory request is refused
(`src/memlog.c`):

```text
*EXPERIMENTAL
MEMORY_LOG=ON
```

It shows the memory reserved for element results, contact and other arrays, and
the memory needed for the first two. "Needed" is calculated from the element
types and their integration points, with one point for each contact element; the
contents of the arrays are not looked at.

The table also shows the equation solver's own figures for its largest
factorization. MUMPS reports what it reserved (`INFOG(18)`) and used
(`INFOG(21)`), PARDISO its peak (`iparm(15)` to `iparm(17)`). SPOOLES, PaStiX
and Accelerate are listed as not reported. The peaks can come at different times
and reserved memory is not always touched, so the figures do not add up to the
peak of the whole program.

## 7. Verification, Validation & Benchmark Infrastructure

To maintain complete scientific and academic rigor, the test harness is explicitly decoupled from Dr. Guido Dhondt's baseline files.

### 7.1 Upstream Directory Isolation
- The `test/` directory contains Dr. Dhondt's 630+ reference input decks and golden output files. This directory is treated as read-only and **remains 100% untouched**.
- All modernized benchmarking, verification runners, result scrapers, and comparison tools reside strictly in **`test_NewLib/`**.

### 7.2 Automated Test Runner (`test_NewLib/run_official_testsuite.py`)
- **Process Sandboxing**: Every test deck runs inside an isolated temporary directory to prevent file collisions during concurrent execution.
- **Process Parallelism**: Runs many decks at once (`--threads-per-job` threads each, default 2) to finish the suite in minutes.
- **Verification against Dr. Dhondt's reference files**:
  - Every deck is checked with Dhondt's `datcheck.pl` / `frdcheck.pl` against `test/<deck>.dat.ref` and `.frd.ref` (0.1 % of the largest value in each block), and the output must have the same number of lines as the reference.
  - The JSON references in `test_NewLib/originaltest_json/` come from this edition's own output; they are compared for information only.
- **CI gate**: a job fails if a deck does not pass and is not listed, with a reason, in `test_NewLib/ci_known_failures/` (decks on which plain CalculiX 2.24 also differs, and solver-specific differences).
- **Exclusion Management**: Automatically identifies and tracks auxiliary dependency decks (such as missing radiation view-factor files `.vwf` or restart files `.rin`), preventing false-positive failure reports.

### 7.3 Multi-Solver Performance Benchmarking (`test_NewLib/benchmark_solvers.py`)
- Automated benchmark sweeps measuring wall-clock factorization time, total solve time, and peak Resident Set Size (RSS memory footprint).
- Tests thread scaling (1, 2, 4, 6, 8+ threads) across linear static cantilever beam elasticity and 10-mode modal eigenvalue extraction.
- Cross-verifies physical output invariance across solvers: confirms tip deflection $u_z$ and peak von Mises stress $\sigma_{vM}$ agreement within numerical tolerance across all solver backends.

---

## 8. Summary of Preserved Upstream Physics

### Changes that can affect results

The MultiSolver edition has exactly one change compared with ccx 2.24 which can
change numerical results: the stable time increment for explicit dynamics
(`src/calcstabletimeincvol.f`, with the matching `smscale` allocation in `arpack.c`,
`arpackcs.c` and `nonlingeo.c`).
See section 9.3 B for the details. It affects only explicit dynamic analyses
(`*DYNAMIC, EXPLICIT`) and mass scaling. This fix will be documented in full and
proposed to upstream separately.

Enhanced also corrects eleven upstream defects which gave wrong results without a
message. There is no switch for the old behaviour. They are checked by
`test_NewLib/run_silent_results_test.py`; for #381 it covers the stiffness and
mass matrices with and without cyclic symmetry (`mafillsm.f`, `mafillsmcs.f`),
not the damping, electromagnetic and fluid matrices. For #368 it covers
`extrapolate.f`:

| Upstream issue | Affected models | Files |
|:---|:---|:---|
| [#283](https://github.com/Dhondtguido/CalculiX/issues/283) | Perturbation steps after `*BUCKLE` or `*MODAL DYNAMIC`, and `*BOUNDARY,FIXED` after `*BUCKLE`: they now refer to the last static or direct dynamic step | `arpackbu.c`, `CalculiX.c` |
| [#306](https://github.com/Dhondtguido/CalculiX/issues/306) | Implicit dynamics with CPE4, CPS4, CAX4, CPE8R, CPS8R or CAX8R: only half the mass was used | `e_c3d.f` |
| [#313](https://github.com/Dhondtguido/CalculiX/issues/313) | Linear static steps in which a prescribed displacement acts on SPRING1 or SPRING2 | `resultsmech.f` |
| [#314](https://github.com/Dhondtguido/CalculiX/issues/314) | Norton creep with A t^m below 1e-20, usual for Pa and s | `incplas.f`, `incplas_lin.f` |
| [#315](https://github.com/Dhondtguido/CalculiX/issues/315) | Kinematic or combined hardening without NLGEOM | `incplas_lin.f` |
| [#335](https://github.com/Dhondtguido/CalculiX/issues/335) | `*SPRING,NONLINEAR` in static steps without NLGEOM: now solved iteratively | `springs.f` |
| [#358](https://github.com/Dhondtguido/CalculiX/issues/358) | Implicit dynamics with only CPE4R, CPS4R, CAX4R, M3D4R, S4R or B31R elements: too small arrays, giving NaN or random results | `allocation.f` |
| [#362](https://github.com/Dhondtguido/CalculiX/issues/362) | Beam section forces in linear steps after the first; also RM of shells, and SBEAM and `*EL VTU` stresses of beams | `resultsprint.f`, `elvtu.c` |
| [#368](https://github.com/Dhondtguido/CalculiX/issues/368) | GLOBAL=NO in a model in which only some elements have an orientation: random nodal results for the others | `extrapolate.f`, `extrapolate_se.f`, `extrapolatefem.f` |
| [#381](https://github.com/Dhondtguido/CalculiX/issues/381) | A dependent node (`*TIE`, `*EQUATION`) which occurs more than once in an element, as in collapsed hexahedra | `mafillsm.f`, `mafillsmcs.f`, `mafilldm.f`, `mafilldmss.f`, `mafillem.f`, `mafillplhs.f` |
| [#392](https://github.com/Dhondtguido/CalculiX/issues/392) | Surface-to-surface contact in a model in which linear and nonlinear MPCs depend on each other | `nonlingeo.c` |

If a restart file is written after a modal dynamic step, the reference state of
the last static step (#283) is not stored in it.

Four more corrections concern multi-step decks and ties. They are checked by
`test_NewLib/run_steps_and_ties_test.py`:

- [#309](https://github.com/Dhondtguido/CalculiX/issues/309): NLGEOM stays active
  in static and dynamic steps after a linear procedure such as `*FREQUENCY` or
  `*BUCKLE`, as described in the manual, until `NLGEOM=NO` (`nlgeomstep.f`). The
  selection is not stored in a restart file written by such a linear step. In the
  same way, steps after a linear procedure take nonlinear materials, contact and
  nonlinear springs into account again.
- [#332](https://github.com/Dhondtguido/CalculiX/issues/332): `*BOUNDARY,OP=NEW`
  no longer removes equations and ties at a node with a `*TRANSFORM`
  (`boundarys.f`, `mpcsubtract.f`).
- [#360](https://github.com/Dhondtguido/CalculiX/issues/360): a node beyond a
  convex edge of the master surface of a `*TIE` is only tied if its distance to
  this edge is within the position tolerance (`gentiedmpc.f`).
- [#361](https://github.com/Dhondtguido/CalculiX/issues/361): a `*TIE` only uses its
  own master surface, and its default tolerance is 2.5 % of the element size of
  this surface instead of the average of all ties (`tiedcontact.c`,
  `gentiedmpc.f`).

Thirty-two more corrections are taken from the
[patch collection of EastElectricSRL](https://github.com/EastElectricSRL/CalculiX/tree/patches);
the numbers are those of its patches, whose pages name who found each problem.
They are checked by `test_NewLib/run_silent_decks_test.py`:

- 03 ([#387](https://github.com/Dhondtguido/CalculiX/issues/387),
  [#311](https://github.com/Dhondtguido/CalculiX/issues/311),
  [#339](https://github.com/Dhondtguido/CalculiX/issues/339),
  [#83](https://github.com/Dhondtguido/CalculiX/issues/83)): a linear equation or
  tie on a node of a rigid body used total displacements where only increments
  are valid. NLGEOM steps stopped, for instance a beam node with a moment and one
  held displacement, or the equation was not satisfied after a large rotation
  (`cascade.c`, `nonlingeo.c`, `nonlinmpc.f`). The reference of `test/scheibe` was
  wrong and is replaced.
- 05: with PaStiX, `*UNCOUPLED TEMPERATURE-DISPLACEMENT` with an unsymmetric
  matrix (contact friction, network elements) stopped or gave wrong results
  (`pastix.c`; also in `cmake/compat/pastix/v6.4.0`, as the next ones). The test
  shows this only in a build with PaStiX.
- 06 ([PR #352](https://github.com/Dhondtguido/CalculiX/pull/352)): with PaStiX,
  memory was lost at each change to double precision. Not checked by the test.
- 07 ([#54](https://github.com/Dhondtguido/CalculiX/issues/54)): with a blank in
  the job name results went to a file with the name before the blank, and an
  existing `.frd` file of that name was deleted (`openfile.f` and others).
- 08: `*COMPLEX FREQUENCY,CORIOLIS` missed frequencies or gave values which are
  no solution. All of them now come from one LAPACK call (`coriolissolve.f`).
- 09 ([#207](https://github.com/Dhondtguido/CalculiX/issues/207)): `*COUPLING`
  with a surface on the edge of shell, membrane, plane or axisymmetric elements
  used the wrong nodes, and the load of `*DISTRIBUTING` could be lost
  (`couplings.f`, `face2dnodes.f`, `face2darea.f`). Faces which cannot be used
  (beams, native shells such as `US3`), and a moment about the straight edge of a
  membrane, now stop with a message.
- 10 ([#174](https://github.com/Dhondtguido/CalculiX/issues/174),
  [#34](https://github.com/Dhondtguido/CalculiX/issues/34)): slave nodes of a
  `*TIE` with a slave face on plane, axisymmetric, shell or beam elements stayed
  free, with a warning only (`gentiedmpc.f`, `mpcinsert.f` and others). Loads and
  supports in tied nodes can change in later steps. A modal step stops if a force
  acts on a degree of freedom which the modes of `*FREQUENCY` do not contain
  (`checkeigdof.c`).
- A `*TIE` with a slave or master face on native shells (`US3`, `US45`, and `S3`
  and `S4` with `FORM=MITC`) was ignored without a message and the parts stayed
  free. The nodes of these faces, and of edges in a slave surface, are now tied in
  the displacements, not in the rotations. Edges as master, and elements without
  faces such as springs, stop with a message (`nativeshellface.f`,
  `nodestiedface.f`, `allocont.f`, `triangucont.f`, `gentiedmpc.f`). Contact with
  native shells is not changed.
- 11 ([#164](https://github.com/Dhondtguido/CalculiX/issues/164)): a support
  displacement of a truss which changed in a later step went to another node
  (`gen3dtruss.f`).
- 12 ([#226](https://github.com/Dhondtguido/CalculiX/issues/226), [#325](https://github.com/Dhondtguido/CalculiX/issues/325)):
  equations which depend on rigid bodies, knots or held rotations kept the
  coefficients of the previous step. A linear or `*FREQUENCY` step after an
  NLGEOM step, also after a restart, or an NLGEOM step after a linear step gave
  wrong results without a message, or stopped. They are now set up in each step
  (`CalculiX.c`, `undeformedmpc.c`). Steps without PERTURBATION use the
  undeformed geometry for them.
- 14 ([#13](https://github.com/Dhondtguido/CalculiX/issues/13), [#231](https://github.com/Dhondtguido/CalculiX/issues/231), [#247](https://github.com/Dhondtguido/CalculiX/issues/247)): rotations and moments on beam and
  expanded shell nodes which change between steps (`*BOUNDARY,OP=NEW`, a new
  moment) were lost or gave huge displacements. On a shell which is inclined to
  the axes only the part of a moment in the shell plane acts; results change,
  since it was too large before (`gen3dboun.f`, `gen3dforc.f`, `usermpc.f` and
  others). Restart files of earlier versions are refused if they contain such a
  rotation or moment, and for most models with trusses: repeat the first run.
- 15 ([#64](https://github.com/Dhondtguido/CalculiX/issues/64)): two rotations held on an expanded shell, as on a
  symmetry plane, could also block the third one, so that the shell was too
  stiff. If the free axis is less than 37 degrees from the shell plane, only one
  rotation in this plane is held now (`gen3dboun.f`, `shellrotmpc.f`,
  `shellrotaxis.f`). To hold both, prescribe all three.
- 16 ([#124](https://github.com/Dhondtguido/CalculiX/issues/124)): moments and rotations on beams bent the beam in a wrong
  direction if the section was not parallel to the global axes, and NLGEOM steps
  with large moments stopped. The rotation of the whole section is used, and the
  stiffness of the moment is added (`beamsectionrot.f`, `beamrotstiff.f` and
  others). In NLGEOM a prescribed rotation is now a rotation vector, as for
  `*RIGID BODY`. The references of `test/beamtor` and `test/rot3` are replaced.
- 17 ([#299](https://github.com/Dhondtguido/CalculiX/issues/299)): a moment on a beam or expanded shell which is new in an NLGEOM
  step wrote outside its memory; the step stopped (`nonlingeo.c`).
- 19 ([#63](https://github.com/Dhondtguido/CalculiX/issues/63)): initial velocities and displacements on beams, expanded shells,
  membranes, trusses and plane elements were ignored without a message if the
  model had no temperatures (`gen3delem.f`).
- 20 ([#59](https://github.com/Dhondtguido/CalculiX/issues/59), [#367](https://github.com/Dhondtguido/CalculiX/issues/367)): in `*DYNAMIC,EXPLICIT` a nodal force on beams,
  expanded shells, membranes or trusses acted on a wrong mass: a free S4 plate
  moved only a third of the right distance, without a message. Rigid bodies on
  these and on plane elements stopped. The mass is now right (`gen3dexplicit.f`,
  `checkexplmpc.c`). An explicit step stops if the solution is not finite, e.g.
  with `*MPC,PLANE`. In Enhanced this also covers meshes of membranes and
  trusses, for which the patch gives a wrong mass. `*RIGID BODY,ELSET` on
  three-node plane elements, membranes and trusses crashed (`rigidbodys.f`).
  The reference of `test/beamcircexpl` is replaced.
  `*RIGID BODY` now accepts expanded shells if complete elements belong to the
  body. An edge alone would be a hinge and is refused, as are beams. Explicit
  steps with shells in a rigid body are slow: the structure of the equations is
  determined in every increment.
- 21 ([#70](https://github.com/Dhondtguido/CalculiX/issues/70)):
  `*SECTION PRINT` with FLUX stopped if the conductivity was orthotropic or
  anisotropic. It now uses the full conductivity and the orientation
  (`printoutface.f`, `resultsprint.f`). Composite shells with such layers are
  not supported and stop with a message.
- 23: a restart after a moment which was new in an NLGEOM step, or with new
  forces on axisymmetric elements, crashed, stopped or gave wrong results. Files
  with missing terms are refused (`CalculiX.c`, `restarts.f`, `calinput.f`).
- 24: in `*DYNAMIC,EXPLICIT` a force on corner nodes of S6, S8 or S8R also acted on a
  wrong mass, without a message (`CalculiX.c`, `gen3dexplforc.f`).
- 25 ([#299](https://github.com/Dhondtguido/CalculiX/issues/299)): in `*MODAL DYNAMIC` and `*STEADY STATE DYNAMICS` with
  PERTURBATION after an NLGEOM step the dependent nodes of rigid bodies had
  wrong displacements (`dynresults.f`).
- 26 ([#288](https://github.com/Dhondtguido/CalculiX/issues/288)): a `*TIE` whose
  surfaces share nodes, or which is given twice with slave and master exchanged,
  stopped with a cascade error. Common nodes are left out with a warning, and
  equations which follow from others are dropped. The same surface as slave and
  master is an error (`gentiedmpclate.f`, `tiedmpccircular.f`).
- 27: `*FREQUENCY` could miss eigenvalues without a message: one of two
  equal ones (round or square parts), a negative one, or all of them if the
  eigenvalues are below about 2 in the units used. If the mass matrix is
  singular it could add false ones. Each list is now checked with K and M and
  corrected (`src/eigencheck.c`): the residuals, a search for further modes, and
  the number of eigenvalues from the signs of the pivots. Messages tell whether
  the list is proven to be complete. A list which passes is not changed.
  In addition to the patch: the count with MUMPS, products on several threads,
  and no stop if ARPACK fails in a repeated calculation.
  The check needs a second factorization and about half as many solutions again:
  with 20 modes the run time rose by 25 % (270,000 equations) to 70 % (950,000).
  `CCX_EIGENCHECK=0` switches it off and gives the old list. Not checked:
  `*BUCKLE`, unsymmetric matrices, and the Accelerate solver. No count: PARDISO,
  `CCX_MUMPS_BLR`, and modes with neither stiffness nor mass.
- 28: `*CFD` with several threads gave other residuals and iteration numbers in
  every run; compressible flow with equations or cyclic symmetry could also
  give wrong velocities and pressures (`applybounfem.f`, `calcdev.f`).
- 29: the time increment of `*DYNAMIC,EXPLICIT` with orthotropic or anisotropic
  materials was wrong, and the results could be NaN. The correct increment can
  be smaller than before (`anisomaxwavspd.f`, `calcstabletimeincvol.f`,
  `linel.f`).
- 30 ([#287](https://github.com/Dhondtguido/CalculiX/issues/287), [#289](https://github.com/Dhondtguido/CalculiX/issues/289)): `*DYNAMIC` steps with held
  rotations or moments on beams and shells, or with joints of beams with an
  offset or different sections, stopped, crashed or gave NaN (`knotini.f`,
  `gen3dboun.f`, `gen3dforc.f`, `nonlinmpc.f`). Results of such joints change, also
  in transient thermal steps.
- 33 ([PR #189](https://github.com/Dhondtguido/CalculiX/pull/189)):
  `*ELSET,GENERATE` with an end value above the last element number lost
  elements or stopped with a memory error (`noelsets.f`).
- 38 ([PR #234](https://github.com/Dhondtguido/CalculiX/pull/234)): `*FREQUENCY`
  stopped with a memory error if SDV was requested in an earlier step
  (`arpack.c`). With cyclic symmetry (`arpackcs.c`) this is not corrected.
- 44 ([#296](https://github.com/Dhondtguido/CalculiX/issues/296)):
  `*BUCKLE` with PERTURBATION after a step which changed the temperature took
  the thermal strain for a part of the buckling load (`arpackbu.c`).
- 46 ([#378](https://github.com/Dhondtguido/CalculiX/issues/378)): in implicit
  dynamics with contact the increment stayed at the minimum while a gap was open
  or a tied contact was in tension (`checkimpacts.f`, `storecontactprop.f`).
- 47 ([PR #205](https://github.com/Dhondtguido/CalculiX/pull/205),
  [#316](https://github.com/Dhondtguido/CalculiX/issues/316)): surface-to-surface
  contact. `PRESSURE-OVERCLOSURE=TABULAR` gave no force, and a long
  `*GAP CONDUCTANCE` table a wrong heat flow (`springforc_f2f.f`,
  `springstiff_f2f.f` and the thermal routines). In static steps with several
  increments the contact was too soft during the first step, or a step in which
  the pair is activated: the compression of the contact was taken for an initial
  overlap. The overlap is now measured once, in the geometry at the start of the
  step (`gencontelem_f2f.f`, `nonlingeo.c`). Results within such steps change; with
  friction also at their end. Slave faces with sides bent inwards could lose
  contact force (`slavintpoints.f`, `sutherland_hodgman.f`). Here it also works
  with a ramped `*CLEARANCE`, which is not in the patch.
- 48: an implicit `*DYNAMIC` or coupled temperature-displacement step after
  `*RESTART,READ` from a static step started with a wrong mass matrix for C3D8R,
  C3D20R and C3D4 elements, also those expanded from shells. In Enhanced this
  includes restart files with damage data (`restartread.f`, `restartshort.f`,
  `allocation.f`).
- 50: `SOLVER=MATRIXSTORAGE,GLOBAL=NO` could store the mass matrix in global
  axes, but the stiffness matrix in local axes (`matrixstorage.c`).
- 53: on round beams (B32, B32R) only 75 % of a prescribed rotation arrived, and a
  held rotation made the beam much too stiff (`gen3dboun.f`). With a Poisson
  ratio it is still somewhat too stiff. `test/beammix` and `test/section4` change.

The interface for an unmodified PaStiX 6 (`cmake/compat/pastix/v6.4.0/pastix.c`)
is used with `-DCCX_USE_PASTIX=ON` and has more corrections, tested with PaStiX 6.5:

- It calculates the residual of each solution. PaStiX does not report a failed
  refinement, and the wrong solution was used, for instance in `test/load1.inp`.
  After mixed precision the equations are now solved again in double precision;
  if the result is still inaccurate there is a warning.
- Double precision is the default. `PASTIX_MIXED_PRECISION=1` gives the mixed
  precision used before.
- OpenBLAS uses one thread within PaStiX, which has its own threads. They blocked
  each other: a model with 86490 equations took more than 60 s instead of 7 s
  with 8 threads.
- PaStiX is no longer the default solver if MUMPS or PARDISO is also compiled in
  (`ini_cal.c`).
- It starts MPI if PaStiX was built with it; otherwise the calculation stopped.

Three upstream crashes are corrected, checked by `test_NewLib/run_crashes_test.py`:

- [#285](https://github.com/Dhondtguido/CalculiX/issues/285): plasticity, creep,
  Mohr-Coulomb and user materials in `*BUCKLE`, `*STATIC,PERTURBATION`,
  `*NO ANALYSIS`, `*MODAL DYNAMIC`, `*STEADY STATE DYNAMICS` and
  `*COMPLEX FREQUENCY` steps. In these linear steps plastic materials are linear
  elastic. The plastic and creep strains of previous steps are not part of the
  response; they are kept for the steps which follow (`linearstate.f`,
  `CalculiX.c`, `linstatic.c`, `arpackbu.c`, `dyna.c`, `steadystate.c`,
  `complexfreq.c`, `expand.c`). SDV and PEEQ can be requested in these steps.
- [#299](https://github.com/Dhondtguido/CalculiX/issues/299): `*MODAL DYNAMIC` with
  nonlinear MPCs, as generated for shells, beams and rigid bodies. Their
  coefficients are now constant during the step, as in the eigenmodes
  (`dyna.c`).
- [#317](https://github.com/Dhondtguido/CalculiX/issues/317): contact pairs which
  together have more slave faces than expected from the mesh, for instance if a
  whole surface is the slave of several pairs (`slavesize.f`, `inicont.c`).

Two cases of cyclic symmetry with nodal diameters larger than zero are handled
differently. In both, upstream uses a wrong phase shift without a message:

- An `*EQUATION` depending on another one which uses a node on the dependent
  sector face was wrong for one order of the cards. This is corrected
  (`cascade.c`).
- A tie, equation or coupling connecting nodes on both sector faces is not
  supported and now stops with an error (`cascade.c`, `arpackcs.c`). For a tie
  this happens if one master element face spans the whole sector: use at least
  two elements. Nodal diameter 0 is still allowed.
  The equations of a `*TIE,MULTISTAGE` are not checked.

`src/modaldynamics.f` also corrects an upstream typo (`SOLVER=PASTIX` on
`*MODAL DYNAMIC` was compared against `'PARDISO'`). It changes behaviour only
for decks that request PaStiX in that step.

**Build setting: multithreaded SPOOLES (`USE_MT`).** On by default
(`CCX_SPOOLES_MT=ON`), like upstream's `Makefile_MT`; upstream's default
`Makefile` and CMake don't define it. With more than one thread, SPOOLES
results can then differ from run to run, and we observed differences from
single-threaded results in eigenvalue as well as static analyses (see
[INSTALL.md](../INSTALL.md#spooles-and-multithreading) and the
[release verification report](https://github.com/carlomontec/CalculiX-CrunchiX-Benchmarks/blob/main/releases/v2.24-multisolver-0.2/equivalence/REPORT.md)).
Plain 2.24 built with `USE_MT` behaves the same way. With
`CCX_NPROC_EQUATION_SOLVER=1`, or a build with `CCX_SPOOLES_MT=OFF`, SPOOLES
results are identical to plain 2.24.

All other changes add solver backends or JSON output, or change performance
(OpenMP in `opmain.c`, which keeps upstream's work split and summation order).
On Linux with SPOOLES on one thread, all 642 decks of the official suite give
byte-identical results to plain 2.24 on one thread, and also when the rest of
CalculiX runs on 4 threads (see the report for the 7 CFD decks that vary in
upstream itself).

- `*CLEARANCE` (face-to-face penalty contact): CCX ramps the clearance from zero in
  every step, so a contact force from an overlap drops and rises again in each later
  step, and in the first step an overlap is ramped twice. Now a card before the first
  step acts as if the mesh had been changed: a gap is active from the start, an overlap
  is ramped once, as any overlap. Slave nodes without an opposite master face in the
  undeformed geometry now get the clearance as well (normal and, if it is replaced, gap
  as meshed from the closest slave node that has one); in CCX they keep the gap as
  meshed, which gives wrong pressures once the parts slide. There is no switch back to
  the old behavior.
  New:
  - the card can be used within a step. `TRANSITION=RAMP` (default) or `STEP` defines
    how the change from the former clearance takes place, and the new one is kept;
  - `OFFSET` is added to the clearance as meshed instead of replacing it;
  - `TABULAR`: values per slave node or node set, e.g. for a conical flange face;
  - `RESET`: back to the clearance as meshed.
  - while it changes, the first iteration of each increment keeps the contact elements
    of the previous increment; otherwise stiff contact (overlap below 1 um) is lost
    before the parts can follow.
  Tests: `test/clearance1.inp` to `clearance5.inp`.
- Face-to-face contact pairs activated with `*MODEL CHANGE` in a static step: an
  overlap is now ramped over the whole step, as the manual describes. CCX ramps it in
  the first increment only and applies the rest at once in the second
  (`gencontelem_f2f.f`, `modelchanges.f`).
- `*PRE-TENSION SECTION, ELEMENT=..., CUT=TIED`: for a pretension cut within a bolt
  modeled by beam elements. CCX constrains only the motion along the axis, so no
  shear force, bending moment or torsion crosses the cut, and the bolt is too soft
  since its sections at the cut are not kept rigid. With `CUT=TIED` the two nodes have
  equal transverse displacements, rotations and temperatures, and both get a knot.
  `CUT=FREE` (default) is the behavior of CCX, e.g. for one B31 as the complete bolt.
  The axis keeps its initial direction in NLGEOM steps, as in CCX
  (`pretensionsections.f`). CCX ignores the parameter with a warning.
  Test: `test_NewLib/run_pretension_beam_cut_test.py`.

### Preserved algorithms

Apart from the change above, the following core CalculiX CrunchiX algorithms remain **100% unaltered**:

1. **Element Formulations**:
   - Linear and quadratic hexahedra (C3D8, C3D8R, C3D20, C3D20R).
   - Linear and quadratic tetrahedra (C3D4, C3D10).
   - Pentahedral wedges (C3D6, C3D15).
   - 1D beams (B31, B31R, B32, B32R) and shell expansions (S4, S4R, S8, S8R).
   - Axisymmetric and plane stress/strain formulations.
2. **Kinematics & Non-Linear Iteration**:
   - Finite strain formulation with polar decomposition of deformation gradient.
   - Non-linear full Newton-Raphson equilibrium iterations with line search (`nonlingeo.c`).
   - Arc-length / Riks method for post-buckling snap-through.
3. **Contact Mechanics**:
   - Node-to-face penalty contact.
   - Face-to-face mortar contact formulations with dual Lagrange multipliers.
4. **Materials & Constitutive Models**:
   - Hyperelasticity (Mooney-Rivlin, Ogden, Neo-Hooke, Arruda-Boyce).
   - Small and large-strain plasticity with isotropic and kinematic hardening.
   - Thermal network flow, radiation, and CFD shallow-water formulations.
   - Standard user material subroutines (`umat.f`, `umat_abaqus.f`, `uexternaldb.f`).

---

## 9. Comprehensive File-by-File Inventory: Added vs. Modified Code

This section provides a detailed audit comparing the repository directly against Dr. Guido Dhondt's upstream CalculiX CrunchiX baseline (`Dhondtguido/CalculiX`).

### 9.1 Summary Statistics
- **Total C/Fortran files in upstream CCX (`src/`)**: ~1,180 files.
- **Files Added in `src/`**: 9 files (4 C source, 3 C headers, 2 standalone Makefiles).
- **Files Modified in `src/`**: 41 files (19 C source/headers, 22 Fortran subroutines/Makefiles).
- **Files Added in Tooling & Build (`test_NewLib/`, root)**: CMake build system, CI/CD, installers, test runner, benchmark suite, and JSON references of the test suite.
- **Core Physics Code Preserved**: > 96% of files in `src/` remain completely untouched.

### 9.2 Newly Added Files in `src/`

| File | Type | Functional Role |
|:---|:---|:---|
| **`src/accelerate_solver.c`** | C Source (446 lines) | Apple Accelerate Sparse Solver backend (macOS native). Implements Cholesky (`SparseFactorizationCholesky`) for symmetric systems and QR/LU for unsymmetric systems. Dynamic P-core affinity binding via `sysctlbyname("hw.perflevel0.logicalcpu")`. |
| **`src/accelerate_solver.h`** | C Header (37 lines) | API interface declaring `accelerate_factor`, `accelerate_solve`, and `accelerate_cleanup`. |
| **`src/mumps.c`** | C Source (324 lines) | MUMPS 5.x interface layer. Translates CCX column-compressed storage (CCS) into coordinate format; manages out-of-core and OpenMP multi-threaded factorization. |
| **`src/mumps.h`** | C Header (47 lines) | API interface declaring `mumps_factor`, `mumps_solve`, and `mumps_cleanup`. |
| **`src/mumps_cp.c`** | C Source (217 lines) | Complex-valued MUMPS backend for cyclic symmetry and harmonic frequency analysis. |
| **`src/json_export.c`** | C Source (516 lines) | High-performance in-memory JSON serializer compliant with RFC 8259. Intercepts step/increment results and outputs `<jobname>.json` with safe `null` serialization for NaN/Inf. |
| **`src/json_export.h`** | C Header (45 lines) | Public lifecycle hooks (`json_init`, `json_start_step`, `json_export_results`, `json_finalize`). |
| **`src/Makefile.mumps`** | Makefile (37 lines) | Standalone fallback Makefile for building CCX with MUMPS. |
| **`src/Makefile.pardiso`** | Makefile (53 lines) | Standalone fallback Makefile for building CCX with Intel oneMKL PARDISO. |

### 9.3 Modified Files in `src/`: Algorithmic & Performance Enhancements

The modifications in existing source files fall into distinct technical categories:

#### A. Critical OpenMP Modernization: Symmetric Sparse Matrix-Vector Multiply
- **`src/opmain.c`**:
  - **Problem in Upstream CCX**: Sparse matrix-vector multiplication $y = A \cdot x$ for lower-triangular symmetric systems previously spawned and joined POSIX threads (`pthread_create` / `pthread_join`) **twice on every single call** (once for partial multiplication `opmt`, and once for vector reduction `opcollect`). In iterative eigenvalue extraction (ARPACK Arnoldi iterations), `opmain` is executed hundreds of times in rapid succession, resulting in severe kernel thread-creation latency and context-switching overhead.
  - **Modernization**:
    1. Replaced dynamic pthread spawning with a persistent OpenMP thread team (`#pragma omp parallel`).
    2. Implemented thread-private accumulation slices (`yy[tid * n]`) with parallel reduction to safely handle off-diagonal symmetric contributions without requiring mutexes or atomic locks.
    3. Implemented a zero-allocation, in-place serial fast path when `num_threads <= 1`, eliminating memory allocation overhead.

#### B. Explicit Dynamics Stability & Portability Fixes
- **`src/calcstabletimeincvol.f`**:
  - Corrected dummy argument dimension for `alpha(*)` (changed from scalar `alpha` to `alpha(*)` and indexed as `alpha(1)`), eliminating modern GFortran array mismatch errors.
  - Initialized previously uninitialized element geometry variables (`nope=8`, `nopes=4`, `nfaces=6`, `weight=8.d0`), preventing undefined behavior in volume calculations.
  - Added string boundary safety (`len_trim(jobnamef(1))`), preventing segmentation faults when jobnames contain no whitespace.
- **`src/getSystemCPUs.c`**:
  - Replaced Linux-only `/sys` filesystem traversal with native, multi-platform CPU detection: `sysctlbyname("hw.logicalcpu")` on macOS, `GetSystemInfo` on Windows, and `sysconf(_SC_NPROCESSORS_ONLN)` on Linux.

#### Solver dispatch completed for CFD, random fields, sensitivity filters and optimisation
- **`src/compfluidfem.c`, `src/randomfieldmain.c`, `src/filterforwardmain.c`, `src/filterbackwardmain.c`, `src/gradientprojection.c`**:
  - These routines only dispatched to SPOOLES, SGI, TAUCS, PARDISO and PaStiX. With MUMPS or Accelerate the factorization and solve were skipped without a message (e.g. FEM CFD diverged with "con2phys: too many iterations"). MUMPS and Accelerate branches were added next to every PARDISO branch, using the main solver instance as upstream does for PARDISO.
- **`src/massless.c`**: massless explicit contact with Accelerate now stops with a clear error. Accelerate has no second instance, so it cannot factor the contact matrix without destroying the main factorization; use SPOOLES, PARDISO or MUMPS.
- Verification: [release verification report](https://github.com/carlomontec/CalculiX-CrunchiX-Benchmarks/blob/main/releases/v2.24-multisolver-0.2/equivalence/REPORT.md), section 3.

#### C. Intel oneMKL PARDISO Stability Modernization
- **`src/pardiso.c` & `src/pardiso_cp.c`**:
  - Modern Intel oneMKL releases suffer from known race conditions and hangs during multi-threaded symbolic factorization when `iparm[1] = 3` (Parallel METIS). Updated to `iparm[1] = 2` (standard sequential METIS nested dissection) across both factorization and solve phases.
  - Added explicit calls to `FORTRAN(pardisoinit,(pt,&mtype,iparm))` to ensure valid internal parameter defaults across different oneMKL runtime versions.

#### D. Structured In-Memory JSON Export Lifecycle Hooks
- **`src/CalculiX.c`**:
  - Added CLI parsing for `-j`, `--json`, and `-json`.
  - Added environment variable detection for `CCX_JSON` and `CCX_EXPORT_JSON`.
  - Integrated `json_init(...)` at startup and `json_finalize(...)` at normal termination.
- **`src/CalculiXstep.c`**:
  - Added step boundary triggers `json_set_meta_stats(...)` and `json_start_step(...)` tracking step type (`STATIC`, `FREQUENCY`, `BUCKLE`, `DYNAMIC`, etc.).
- **`src/results.c`**:
  - Integrated `json_export_results(...)` to capture nodal displacements (`U`), reaction forces (`RF`), element stresses (`S`), and strains (`E`) at print intervals.
- **`src/effectivemodalmass.f`**:
  - Restored missing newline formatting delimiter to ensure valid output parsing.

#### E. Multi-Solver Dispatch in C Analysis Routines (13 files)
The following analysis routines were updated to dispatch matrix factorizations, solves, and memory cleanups to MUMPS (`isolver=9`) and Apple Accelerate (`isolver=11`):
1. **`src/linstatic.c`**: Linear static step factorizations and solves.
2. **`src/nonlingeo.c`**: Non-linear Newton-Raphson equilibrium iterations (plasticity, contact, large deformation).
3. **`src/arpack.c`**: Arnoldi shift-and-invert spectral transformation loop for natural frequency extraction.
4. **`src/arpackbu.c`**: Linear buckling eigenvalue factorizations.
5. **`src/arpackcs.c`**: Cyclic symmetry frequency analysis.
6. **`src/dyna.c`**: Direct integration dynamic analysis.
7. **`src/dynboun.c`**: Boundary acceleration equations.
8. **`src/dudsmain.c`**: Sensitivity analysis displacement derivatives.
9. **`src/electromagnetics.c`**: Electromagnetic potential equations.
10. **`src/massless.c`**: Massless structural dynamic factorizations.
11. **`src/objectivemain_se.c`**: Superelement objective function gradient evaluations.
12. **`src/radflowload.c`**: Cavity radiation and thermal fluid network equations.
13. **`src/steadystate.c`**: Harmonic steady-state dynamics frequency sweeps.

#### F. Multi-Solver Keyword Recognition in Fortran Input Parsers (14 files)
The following card reader subroutines were updated to recognize `SOLVER=MUMPS` (`isolver=9`) and `SOLVER=ACCELERATE` (`isolver=11`) parameters:
1. **`src/statics.f`** (`*STATIC`)
2. **`src/frequencys.f`** (`*FREQUENCY`)
3. **`src/buckles.f`** (`*BUCKLE`)
4. **`src/dynamics.f`** (`*DYNAMIC`)
5. **`src/modaldynamics.f`** (`*MODAL DYNAMIC`)
6. **`src/steadystatedynamicss.f`** (`*STEADY STATE DYNAMICS`)
7. **`src/heattransfers.f`** (`*HEAT TRANSFER`)
8. **`src/couptempdisps.f`** (`*COUPLED TEMPERATURE-DISPLACEMENT`)
9. **`src/uncouptempdisps.f`** (`*UNCOUPLED TEMPERATURE-DISPLACEMENT`)
10. **`src/substructuregenerates.f`** (`*SUBSTRUCTURE GENERATE`)
11. **`src/electromagneticss.f`** (`*ELECTROMAGNETICS`)
12. **`src/cfds.f`** (`*CFD`)
13. **`src/greens.f`** (`*GREEN`)
14. **`src/viscos.f`** (`*VISCO`)

---

### 9.4 Newly Added Tooling, Test & Infrastructure Files

| File / Directory | Category | Functional Purpose |
|:---|:---|:---|
| **`CMakeLists.txt`** | Build | Unified cross-platform CMake build configuration supporting Linux, macOS, and Windows. |
| **`install.sh`** | Installer | Single-command automated installation script for Linux and macOS. |
| **`install.ps1`** | Installer | Single-command automated PowerShell installer for Windows MSYS2 UCRT64. |
| **`.github/workflows/ci.yml`** | CI/CD | GitHub Actions multi-solver testing matrix across Ubuntu x86_64, macOS Apple Silicon, and Windows MSYS2. |
| **`test_NewLib/run_official_testsuite.py`** | Verification | Sandboxed multi-process test runner validating against 630+ official decks. |
| **`test_NewLib/benchmark_solvers.py`** | Benchmarking | Automated thread-scaling benchmark script measuring wall time, peak memory (RSS), and physical accuracy. |
| **`test_NewLib/generate_json_references.py`** | Verification | Tool to generate `.json.ref` files from this edition's output, after checking it against Dhondt's reference files. |
| **`test_NewLib/json_checker.py`** | Verification | Pure Python in-memory numerical comparator for JSON output validation. |
| **`test_NewLib/originaltest_json/*.json.ref`** | Verification | JSON export of the official test decks, from this edition's output; compared for information only (Dhondt's `.dat.ref` / `.frd.ref` decide the result). |
| **`third_party/mumps/`** | Vendor Archive | Pinned source archive (`MUMPS_5.9.1.tar.gz`) with SHA-256 integrity check and macOS build rules. |
| **`third_party/spooles/`** | Vendor Archive | Pinned source archive (`SPOOLES_2.2.tar.gz`) with SHA-256 integrity check for macOS. |

---

## 10. Upstream Synchronization Log

| Date | Upstream range | Notes |
|:---|:---|:---|
| 2026-11-20 | `0787781..57a4e71` (39 commits) | Merged into branch `merge/upstream-2026-11`. Upstream's new native CMake build (`cmake/`, `CMakePresets.json`) is kept for reference only; this fork's `CMakeLists.txt` remains the supported build. `src/date.pl` was replaced upstream by `src/buildinfo.c` (`ccx_compiletime`), which is not listed in `Makefile.inc` and is therefore added explicitly in `CMakeLists.txt` and `src/Makefile`. Upstream `INSTALL.md` archived as `doc/INSTALL_upstream.md`. Fixed JSON export for decks that request `*EL PRINT` before `*NODE PRINT`. Details: [merge report](https://github.com/carlomontec/CalculiX-CrunchiX-Benchmarks/blob/main/upstream-merges/2026-11/REPORT.md). |
| 2026-11-23 | `57a4e71` = ccx 2.24 | Verified that the official `ccx_2.24.src.tar.bz2` matches `57a4e71` (tag `ccx-2.24-upstream`); `tools/verify_upstream_release.py`. Version strings set to `Version 2.24` as in the release, with an extra `MultiSolver edition` banner line. Upstream's `CMakeLists.txt` and `CMakePresets.json` kept verbatim in `cmake/upstream/`. Release `v2.24-multisolver-0.2`. Details: [UPSTREAM_2.24.md](UPSTREAM_2.24.md). |
