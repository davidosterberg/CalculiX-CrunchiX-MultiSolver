# US3 free-patch modal crash: pickup notes

## Status

The intermittent higher-mode crash is **not fixed**. The branch includes the
current experimental US3 work and its tests so the investigation can resume
from the same source revision. Do not treat the optional US3 null-mode penalty
as accepted; representative assembled spectra and mode shapes still need to
be assessed.

The reproducible unconstrained case is
`test_NewLib/native_shells/free_us3_15.inp`: a 2x2 mesh of eight US3 triangles,
600 x 600 mm, 10 mm thick, with all six DOFs free. It requests 15 modes at zero
penalty. The 9-mode free-patch test has completed and shown six near-zero rigid
modes followed by elastic modes. Requests for 10-15 modes have intermittently
failed on Windows.

## Linux reproduction

Use a clean Linux checkout of this branch and install the normal build
dependencies for the repository, including CMake, Ninja, a C/Fortran compiler,
ARPACK, and MUMPS development libraries. Build separately from any existing
build directory. For example, from the repository root:

```bash
cmake -S . -B build/us3-modal-linux -G Ninja \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCCX_USE_ARPACK=ON \
  -DCCX_USE_MUMPS=ON \
  -DCCX_USE_OPENMP=OFF
cmake --build build/us3-modal-linux --target CalculiX -j
```

If system MUMPS is not available, configure with another supported direct
solver, but record which solver was used. Keep the case output separate:

```bash
mkdir -p /tmp/us3-modal-free-15
cp test_NewLib/native_shells/free_us3_15.inp /tmp/us3-modal-free-15/
cd /tmp/us3-modal-free-15
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /path/to/repository/build/us3-modal-linux/CalculiX free_us3_15
```

Run the same deck repeatedly (at least 10 times), preserving each run's output
in a distinct directory or copying its `.dat`, `.sta`, `.frd`, and console log
before the next run. Record the compiler and library versions, build options,
solver executable, exit status, and whether the complete frequency table and
result files were written. A successful Linux run alone does not establish
that the Windows failure is fixed; if Linux fails, rerun with AddressSanitizer
or Valgrind where the dependencies/build permit and retain the full report.

## Windows debugger finding

On the originating Windows machine, an isolated `-O0 -g` build and GDB 18.1
reproduced Windows heap-corruption detection (`0xC0000374`) while the Fortran
runtime handled the first eigenvalue-output write in `src/writeev.f:36`. The
stack enters the Windows UCRT allocator through `libgfortran`; this is where
the corruption was detected, not necessarily where it originated. ARPACK
eigenvalue extraction had returned before this write. No source fix or
debugging instrumentation remains in `src/arpack.c`.

The Windows artifacts (debug executable, GDB log, and case directory) are
machine-local under `C:/Users/davos/AppData/Local/Temp/opencode/us3-modal-debug`
and are intentionally not part of this commit. Rebuild them on the new machine
rather than copying the executable across platforms.

## Next investigation steps

1. Establish whether the same 15-mode case fails on Linux with the same source
   revision and a recorded ARPACK/MUMPS configuration.
2. If it fails, get a sanitizer/debugger report for the first invalid access.
   If it passes repeatedly, compare Windows/Linux compiler and runtime
   configurations; do not conclude that the Windows runtime is the cause from
   platform comparison alone.
3. Keep the free patch unconstrained during crash investigation. Do not change
   the completed in-plane convergence study. Preserve finite-angle objectivity,
   nonlinear tangent tests, and buckling as shell-roadmap goals.
4. Only implement a source fix after identifying the faulty operation, then
   rerun repeated 15-mode free US3 tests and the 15-mode S4 comparison. Check
   modal shapes as well as frequencies.
