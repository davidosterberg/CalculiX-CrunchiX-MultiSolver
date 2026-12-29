# CalculiX Enhanced fork guidance

The product and GitHub default branch is `main`. Normal Enhanced contributions
branch from and target `main`; `integration/enhanced` is maintainer staging
for multi-feature/vendor updates, not the public contribution baseline. Follow
`docs/FORK_WORKFLOW.md`: `origin` is this fork, `midstream` is Carlo, and
`upstream` is Dhondt. Clean vendor branches contain no local features.
Keep distribution branding separate from portable numerical feature commits.
Preserve compatibility names and upstream copyright/license notices.

- Keep `main` as the maintained Enhanced product, never as a vendor mirror.
- Keep vendor branches pristine; fast-forward them from their matching remotes.
- Maintained feature extensions can use the smallest branch with their real
  prerequisites. Standalone contributions to Carlo/Dhondt use the intended
  recipient's baseline and must exclude unrelated product branding.
- Preserve published history; use normal merges/fast-forwards, not force pushes.
- Integration and promotion need relevant validation; never claim that a
  tracking vendor revision was integrated or tested merely because it was fetched.
- Contributor instructions are in `CONTRIBUTING.md`; workflow details and
  baseline provenance are in `docs/FORK_WORKFLOW.md`.

## Nonlinear diagnostics guidance

The integrated nonlinear diagnostics work has the goal of better
observability for nonlinear finite-element convergence—not automatic solver
retuning.

## Branch scope

- Compile nonlinear diagnostics in all builds, but keep JSONL recording opt-in
  at run time. Diagnostics must not change convergence decisions or the
  solver's numerical path.
- Prioritize trustworthy iteration, cutback, and contact-site observations that
  help users investigate difficult solves.
- For contact, report states at the formulation's actual contact sites. Do not
  present integration-point states as nodal values or equate site, node,
  element, and spring counts.
- Keep the shared contact-site record formulation-extensible. Add
  formulation-specific producers/adapters; use `unknown` or `null` when a
  formulation does not provide a state or measure. Never infer unavailable
  contact quantities.
- Export calculated contact-site state as a distinct ParaView dataset. Do not
  interpolate categorical contact states onto the structural mesh as if they
  were structural nodal results.
- Preserve existing aggregate diagnostics where supported and document their
  exact counting/decision semantics.

## Out of scope unless explicitly requested

- Automatically changing time increments, convergence tolerances, contact
  parameters, or other solver controls.
- Claiming that diagnostics alone establish physical validity or a unique cause
  of non-convergence.
- Implementing every contact formulation in one change; extend support through
  adapters while retaining the shared schema semantics.
- Replacing FRD or conflating the results JSON exporter with nonlinear
  iteration/contact diagnostics.

## Development and validation

- Preserve uncommitted changes and existing test inputs/results. Do not overwrite
  user data or run large study analyses unless explicitly requested.
- Diagnostics are compiled into all builds; when changing shared call sites or
  APIs, verify both run-time recording enabled and disabled.
- Run relevant tests and a small contact smoke case when changing contact-site
  instrumentation. Validate JSONL records by parsing them, checking their
  step/increment/attempt/iteration context, and confirming values against the
  formulation's source calculations.
- For ParaView changes, check that only existing site records produce contact
  VTU/PVD output, arrays remain categorical/site-associated, and every PVD
  reference exists.
- Update `docs/NONLINEAR_DIAGNOSTICS.md` for current behavior and
  `docs/CONVERGENCE_DIAGNOSTICS_ROADMAP.md` when changing branch goals or scope.
- Before suggesting changes to a model or solver controls, distinguish
  measured facts from hypotheses and state what diagnostics are unavailable.
