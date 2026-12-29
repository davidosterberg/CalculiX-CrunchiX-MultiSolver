# CalculiX Enhanced: fork maintenance

**Working identity:** CalculiX Enhanced, executable `ccx_enh`. This is a
development distribution, not an official Dhondt or Carlo release. The name
is provisional; it is deliberately not baked into numerical implementations.

## Remotes and branches

| Remote | Repository | Role |
| --- | --- | --- |
| `origin` | `davidosterberg/CalculiX-CrunchiX-MultiSolver` | This fork |
| `midstream` | `carlomontec/CalculiX-CrunchiX-MultiSolver` | Carlo's MultiSolver development |
| `upstream` | `Dhondtguido/CalculiX` | Dhondt's upstream solver |

The remote names used to be `upstream` for Carlo and `dhondt` for Dhondt;
they were renamed to the table above. Git remote configuration is shared by
linked worktrees. A fresh clone must configure its own extra remotes:

```bash
git remote add midstream https://github.com/carlomontec/CalculiX-CrunchiX-MultiSolver.git
git remote add upstream https://github.com/Dhondtguido/CalculiX.git
git fetch midstream
git fetch upstream
git branch --track vendor/carlo midstream/main
git branch --track vendor/dhondt upstream/master
```

| Branch | Policy |
| --- | --- |
| `vendor/carlo` | Exact copy of `midstream/main`; fast-forward updates only |
| `vendor/dhondt` | Exact copy of `upstream/master`; fast-forward updates only |
| `main` | Enhanced product and GitHub default branch; normal PR base and target |
| `integration/enhanced` | Maintainer staging for multi-feature/vendor integration before promotion to `main` |
| `work/us3-shells`, `work/us6-shells` | Maintained shell feature work, without product branding |
| `maintained/nonlinear-diagnostics` | Maintained diagnostics work, without product branding |
| `feature/...`, `fix/...` | Focused changes based on actual dependencies |

`main` contains the Enhanced features and branding, not a clean copy of Carlo.
Its initial promotion fast-forwards the former Carlo-only `2d1acc2` baseline
to the validated product history; no existing commits are replaced. The old
`origin/integration/clean` (`e70b5ec`) remains untouched for historical reference.
Clean source tracking belongs on the vendor branches, not `main`.

## Initial product baseline (29 December 2026)

- Carlo baseline: `2d1acc2`, also the original local/remote `main`.
- Native shells: merged `work/us6-shells` at `5e64f5a`, including its US3
  ancestry, UBUSH, rigid-body support, VTU/thickness and utilization criteria.
- Diagnostics: merged `maintained/nonlinear-diagnostics` at `80164be`, including
  the previously unpushed Newton-vector commit. This does not push that branch.
- MUMPS OOC/factor-reuse prerequisites are already in both feature histories.
- Not included: `work/mitc-plasticity`, the performance experiment branch,
  or `fix/json-export-sets` beyond anything already in the selected ancestry.
- `vendor/dhondt` points to `ca981bc` at setup; this is a tracking snapshot,
  **not** a claim that all current Dhondt changes were integrated. The inherited
  official 2.24 baseline is documented in `UPSTREAM_2.24.md`.

The merge keeps native-shell early cutbacks going directly to
`checkconvergence`, after the normal-iteration diagnostic block. No diagnostic
residual is fabricated for an assembly that aborted before the solve.

## Where to start new work

**Normal Enhanced contributions:** branch from the latest `origin/main` and
open the PR against `main`. Contributors do not need to discover which of the
maintainer's shell/diagnostics work branches contains the current product.

```bash
git fetch origin
git switch -c feature/my-enhancement origin/main
```

For maintained feature work or contributions intended for an external project,
choose the smallest baseline containing the real dependencies:

```bash
# Independent improvement to offer Carlo
git switch -c feature/standalone-improvement vendor/carlo

# Independent upstream solver fix
git switch -c fix/upstream-improvement vendor/dhondt

# Extension needing existing native-shell infrastructure
git switch -c feature/shell-extension work/us6-shells

# Work requiring the combined Enhanced product
git switch -c feature/cross-feature-work origin/main
```

Use a new linked worktree instead of switching an occupied feature worktree.
Do not merge diagnostics into the shell branch (or vice versa) as a substitute
for product integration. Integrate and validate the feature in the product
branch. A contribution to Carlo/Dhondt must include or explicitly identify its
prerequisites, but not unrelated branding. Never cherry-pick only the last
commit of a dependent feature and assume it is standalone.

For maintainer integration, start staging from current `main`, then merge the
selected work/vendor branch and test the combined response. Inspect status and
ancestry before each merge; do not overwrite a staging branch with pending work.
If staging and `main` have diverged, incorporate current `main` and retest before
promotion. Prefer a fast-forward promotion when possible:

```bash
git switch main
git merge --ff-only integration/enhanced
git push origin main
```

Only promote validated work with explicit authorization. A normal PR can also
be merged directly into `main` after review and relevant CI checks; staging is
not a mandatory extra branch for every small change. Published product history
is not routinely rebased. Branch-protection requirements are a separate hosted
repository setting; this policy does not claim they have been configured.

## Updating external sources

Inspect branch/worktree status and fetch first. Update the clean vendor
branches without editing them:

```bash
git fetch midstream
git switch vendor/carlo
git merge --ff-only midstream/main

git fetch upstream
git switch vendor/dhondt
git merge --ff-only upstream/master
```

Then merge the selected source into a temporary integration branch and run
relevant tests before merging it into the product. Carlo may already include
some Dhondt updates: inspect ancestry and the synchronization log rather than
importing a second copy of the same patch. Use real merges for published
product history. Rebase only unpublished work, or explicitly authorized history.
Never add product commits to vendor branches or force-push shared history.

## Identity and builds

```bash
cmake -S . -B build/enhanced-dev -DCCX_SPOOLES_MT=OFF
cmake --build build/enhanced-dev --parallel
build/enhanced-dev/ccx_enh -v
```

On Windows the executable is `build/enhanced-dev/ccx_enh.exe` (MSYS2 UCRT64
C/Fortran compilers and Ninja must be configured). The CMake target remains
`CalculiX`; a compatibility `CalculiX.exe`/`CalculiX` is copied into the build
directory. Installation provides `ccx_enh`, `CalculiX`, and `ccx` names, with
the platform's executable suffix. Install into a **separate prefix**, not over
an existing upstream or Carlo installation.

The rebrandable settings are in `cmake/EnhancedIdentity.cmake`:

```bash
cmake -S . -B build/another-name \
  -DCCX_PRODUCT_NAME="Another Name" \
  -DCCX_PRODUCT_VERSION="0.1.0-dev" \
  -DCCX_EXECUTABLE_NAME="another_ccx"
```

Product version is separate from the CalculiX base version. CMake collects
the full Git revision and clean/dirty/unknown state on **every build**, not
just configuration. Dirty includes staged, unstaged and unignored untracked
files. A source archive or legacy Makefile build reports unavailable provenance
as `unknown`; it never pretends to be a clean release.

Identity appears in `-v`, the console banner, FRD program/version metadata,
and a per-job `<job>.build.json` sidecar. The sidecar includes compiler IDs,
enabled direct solvers, the configured default, integer size, OpenMP and CPU
tuning options. These are build settings, **not** evidence of the solver,
thread count or environment selected for every step at run time. The sidecar
is written at job start and does not prove a successful solve. Reusing the
same job name replaces it along with other job outputs. Metadata-write failure
warns without changing solver control flow.

Deck syntax, result-array names, legacy `.dat`/`.sta`/`.cvg` layouts, numerical
formulations, warranty text and copyright notices are not globally renamed.
Do not interpret the new name as validation of every capability.

For a calculation report retain the source commit, sidecar, executable SHA-256,
input deck and result files. Hash the **actual executable used**, e.g.:

```powershell
Get-FileHash .\build\enhanced-dev\ccx_enh.exe -Algorithm SHA256
```

The runtime sidecar does not calculate the executable hash or reconstruct a
dirty source tree; use clean, tagged, archived builds for released studies.
Release tags should have a distribution-specific prefix, e.g. `enh-v0.1.0`,
and accompany tested source plus GPL notices. No release is created by setup.

## Scope of the first branding layer

The main CLI and FRD metadata are branded; existing installer/release scripts,
library integrations and some legacy output headers are inherited from Carlo
and may still say CalculiX/MultiSolver. In particular, Carlo's installer URLs
install **his distribution**, not Enhanced. Publishing Enhanced installers,
packages and benchmark badges is separate release work. Until then, build the
selected product branch directly and preserve its build sidecar.

## Setup validation

Validated on Windows using MSYS2 UCRT64 GCC/gfortran, MUMPS, ARPACK and
OpenMP, with `CCX_SPOOLES_MT=OFF`:

- CTest: beam, cube and Enhanced identity tests (3/3).
- Identity generation: clean, staged/unstaged/untracked dirty trees, new
  commits without reconfiguration, unchanged-header timestamps, C-string
  escaping, and unknown provenance for archives nested in another repository.
- Configurable alternate product/version/executable name; isolated installation
  with primary, `CalculiX.exe` and `ccx.exe` binaries, without symlink privileges.
- Native-shell multi-criterion suite: 45 cases each with diagnostics on and off.
- Max Strain: 58 cases with diagnostics on.
- Rigid bodies: 65 checks with diagnostics on, including expanded-shell rejection.
- Thickness: 27 cases / 34 VTU frames.
- UBUSH: all five probes. The mixed-ring probe now explicitly selects native
  MITC4+ shells, consistent with rigid-body membership restrictions.
- Newton-vector diagnostics: opt-in recording and numerical-path neutrality.
- Small frictional face-to-face contact (`contact5.inp`, separately copied
  decks): 2 iteration records and 56 contact-site snapshots, valid JSONL context
  against `.cvg`, supported non-null state counts and expected slave/master
  faces. Recording on/off produced byte-identical `.dat`, `.sta` and `.cvg`.

This is focused integration validation, **not** a full official-suite run,
cross-platform certification, or proof of physical validity. Retained study
inputs/results, existing installed solver binaries, feature worktrees and
their uncommitted changes were not replaced.
