# Contributing to CalculiX Enhanced

**Base normal contributions on `main` and target pull requests at `main`.**
It is the Enhanced product branch, including the maintained shell and
diagnostic capabilities. It is not a mirror of Carlo's or Dhondt's repository.

```bash
git fetch origin
git switch -c feature/my-enhancement origin/main
```

In your own GitHub fork, `origin` normally names your fork rather than David's;
fetch the current Enhanced `main` from the remote you configured for
`davidosterberg/CalculiX-CrunchiX-MultiSolver` before creating your branch.

## Changes and validation

- Keep a PR focused. Separate numerical changes from branding, packaging and
  unrelated cleanup wherever practical.
- Preserve established input syntax, result semantics, copyright notices and
  licenses. Document intentional extensions and compatibility changes.
- Add small, repeatable regressions for the changed behavior. State which
  executable/build, cases and test suites were checked, and what was not tested.
- Do not infer physical validity from convergence alone. Document capability
  limits and unavailable diagnostics instead of inventing quantities.
- Nonlinear diagnostics remain compiled into every build and opt-in at runtime;
  changes affecting shared paths should test recording enabled and disabled.
- Follow `AGENTS.md` for repository guidance and the existing test layout under
  `test_NewLib/`. Do not replace retained study inputs/results with test outputs.

See `docs/FORK_WORKFLOW.md` for build identity, source provenance and maintainer
integration policy. `integration/enhanced` is a staging branch for larger
integrations; ordinary PRs do not need to target it or the feature work branches.

## Contributing changes back to Carlo or Dhondt

Those are separate contribution targets. Use their current baseline for an
independent fix, or explicitly identify the prerequisites for a dependent
feature. Exclude unrelated Enhanced branding and other product features.
Clean `vendor/carlo` and `vendor/dhondt` branches help maintainers prepare such
contributions; never add local features to the vendor branches themselves.
