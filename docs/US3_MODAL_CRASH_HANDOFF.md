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

Linux trial completed on 2026-12-16 using this checkout and a separate Debug
build at `build/us3-modal-linux`. The environment had GCC/GFortran 16.2.1,
ARPACK 3.9.1, sequential MUMPS 5.9.2, and OpenBLAS 0.3.34. Ninja was not
installed, so CMake used its default generator. The requested OpenMP-off
configuration compiled but failed to link (`omp_get_thread_num_` unresolved);
the successful diagnostic build had OpenMP enabled and was run with
`OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`.

```bash
cmake -S . -B build/us3-modal-linux \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCCX_USE_ARPACK=ON \
  -DCCX_USE_MUMPS=ON \
  -DCCX_USE_OPENMP=ON
cmake --build build/us3-modal-linux --target CalculiX --parallel 4
```

The 15-mode case was run 10 times in separate directories. All runs exited 0
and wrote `.dat` and `.frd` files with 15 eigenvalue rows. However, **all 10
also logged `*ERROR in d[n,s]aupd: info=-9999` and `IPARAM(5)=45`**. For this
status, 45 is the partial factorization size, not the converged eigenvalue
count.
Thus, the Windows heap-corruption crash did not reproduce on Linux, but the
ARPACK status is a repeatable unresolved issue; exit status and output
completeness alone should not be treated as an unqualified solver success.
The 9-mode baseline completed and reported six near-zero modes.

The preserved 10-run outputs and logs are under
`/tmp/opencode/us3-modal-linux-t20h_b_j/`. This path is machine-local. To repeat
the case, keep output separate and retain each run's files:

```bash
mkdir -p /tmp/us3-modal-free-15
cp test_NewLib/native_shells/free_us3_15.inp /tmp/us3-modal-free-15/
cd /tmp/us3-modal-free-15
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /path/to/repository/build/us3-modal-linux/CalculiX free_us3_15
```

When repeating, record compiler/library versions, build options, solver,
process status, ARPACK `info`, and output completeness. Linux completion does
not establish that the Windows failure is fixed or identify its cause.

### Follow-up diagnostics

Temporary diagnostics were added around `dsaupd`/`dseupd`, then removed from
`src/arpack.c` after the test. The diagnostic executable remains in the ignored
build directory. For the 15-mode case it reported `n=54`, `nev=15`, `ncv=54`,
`dsaupd info=-9999`, `ido=99`, one Arnoldi update iteration, and
`iparam[4]=45`; `dseupd` returned `info=0`. The 9-mode case reported `ncv=45`,
`dsaupd info=0`, nine converged Ritz values, and `dseupd info=0`.

A separate mode-count sweep found a Linux abort for requests of 10–13 modes
(two trials each, exit `-6`), while 9, 14, and 15 modes completed in both
trials. A GDB run for 10 modes stopped in glibc's `malloc` with
`malloc(): unaligned tcache chunk detected`; the stack was in MUMPS memory
cleanup (`dmumps_`, called by `mumps_cleanup` at `src/mumps.c:46`, job `-2`).
That was the detection point, not the origin. A Valgrind 3.25.1 Memcheck run
of the same 10-mode case identified the first invalid writes in `dseupd_`
(`src/arpack.c`, eigenvalue extraction call at the time of the run). The C
caller allocates `d` for `nev` doubles, as required by the documented DSEUPD
interface. ARPACK's `dsaupd` documentation defines `info=-9999` specially:
`iparam[4]` (Fortran `IPARAM(5)`) then reports the size of the *partial
factorization built*, not the number of converged Ritz values. For this
10-mode run it was 45 (`n=54`, `ncv=50`), and the caller nevertheless invoked
`dseupd`. DSEUPD interpreted that field as the converged count and copied 45
values into the 10-value `d` array, overrunning it. Valgrind also reported
writes into freed MUMPS-managed heap blocks adjacent to that overflow. This
points to an ARPACK error-handling bug in the CalculiX caller; it does not
currently indicate an ARPACK library defect.

The line-buffered 10-mode diagnostic confirmed the sequence:
`dsaupd info=-9999`, `ido=99`, `n=54`, `nev=10`, `ncv=50`,
`iparam[2]=1`, `iparam[4]=45`, followed by `dseupd info=0`. The corresponding
console log is `/tmp/opencode/us3-modal-arpack-linebuffered/modes-10/console.log`.
ARPACK 3.9.1 source documents this special status in
[`dsaupd.f`](https://github.com/opencollab/arpack-ng/blob/3.9.1/SRC/dsaupd.f)
and shows `dsaup2` returning the partial factorization size through `np` when
it cannot extend the factorization in
[`dsaup2.f`](https://github.com/opencollab/arpack-ng/blob/3.9.1/SRC/dsaup2.f).
[`dseupd.f`](https://github.com/opencollab/arpack-ng/blob/3.9.1/SRC/dseupd.f)
uses `IPARAM(5)` as `nconv`, so calling it with the `-9999` state causes the
observed overrun.

The 9-mode control completed under Valgrind without invalid reads or writes;
it reported only zero-size `realloc` diagnostics. Its ARPACK state was
`nev=9`, `ncv=45`, `info=0`, and `iparam[4]=9`. The 10-mode Valgrind run
terminated after Memcheck detected the invalid writes. The log is at
`/tmp/opencode/us3-modal-valgrind/modes-10/valgrind.log`; the control log is
at `/tmp/opencode/us3-modal-valgrind/modes-9/valgrind.log`. These logs and the
mode-count sweep are machine-local.

### Caller-side safety fix

`src/arpack.c` now refuses eigenvalue extraction if `dsaupd` returns a negative
status or if `iparam[4]` is outside `[0,nev]`. For `info=-9999`, the diagnostic
labels `iparam[4]` as the partial factorization size, not a converged-value
count. This prevents `dseupd` from treating that size as the number of values
to write into the `nev`-sized output array. The run exits through CalculiX's
standard error stop instead of continuing with invalid eigenvalue output.

After the change, the 10-mode Valgrind run exits with status 201 and reports
`info=-9999`, partial factorization size 45, and “refusing eigenvalue
extraction”; Memcheck reports no invalid reads or writes. The 9-mode control
still completes successfully under Valgrind, also without invalid reads or
writes. Both runs still report unrelated zero-size `realloc` diagnostics.
Updated logs are `valgrind-after.log` in the same machine-local 10- and 9-mode
directories noted above.

The immediate investigation target is why `dsaupd` cannot build the full
requested Lanczos factorization for mode counts 10–13 and why the partial
factorization size is 45. The output corruption has a clear caller-side
mechanism: CalculiX calls `dseupd` after `info=-9999`, although the
`IPARAM(5)` value then has different semantics. Do not treat MUMPS cleanup as
the corruption source based on the earlier backtrace.

## Windows debugger finding

On the originating Windows machine, an isolated `-O0 -g` build and GDB 18.1
reproduced Windows heap-corruption detection (`0xC0000374`) while the Fortran
runtime handled the first eigenvalue-output write in `src/writeev.f:36`. The
stack enters the Windows UCRT allocator through `libgfortran`; this is where
the corruption was detected, not necessarily where it originated. ARPACK
eigenvalue extraction had returned before this write. The temporary diagnostic
instrumentation has been removed; the Linux-derived caller-side safety guard
is now present in `src/arpack.c`.

The Windows artifacts (debug executable, GDB log, and case directory) are
machine-local under `C:/Users/davos/AppData/Local/Temp/opencode/us3-modal-debug`
and are intentionally not part of this commit. Rebuild them on the new machine
rather than copying the executable across platforms.

## Next investigation steps

1. Diagnose why `dsaupd` cannot build the full Lanczos factorization for
   `nev=10–13`, including the effects of the frequency default `ncv=5*nev`
   and its clamp to `n=54`. Compare with another ARPACK version/build.
2. Rerun the failing mode counts under Valgrind after any correction, then
   obtain further Windows diagnostics and compare ARPACK/compiler/runtime
   configurations. Do not infer the Windows runtime is the cause from the Linux
   comparison alone. Consider a separate fix for the OpenMP-off link
   configuration if that build mode is needed for diagnosis.
3. Keep the free patch unconstrained during crash investigation. Do not change
   the completed in-plane convergence study. Preserve finite-angle objectivity,
   nonlinear tangent tests, and buckling as shell-roadmap goals.
4. After identifying and fixing the incomplete-factorization cause, rerun
   repeated 15-mode free US3 tests and the 15-mode S4 comparison. Check modal
   shapes as well as frequencies.
