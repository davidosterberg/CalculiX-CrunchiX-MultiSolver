# Nonlinear convergence diagnostics: branch goals

## Purpose

This branch improves the information available when a nonlinear finite-element
analysis is difficult to converge. Its immediate purpose is **observability**:
make solver and contact behavior easier to inspect so users can form and test
better model or analysis changes. Diagnostics should help users understand a
solve; they should not silently change its numerical behavior.

## Goals for this branch

1. **Record nonlinear iteration behavior.** Provide optional, machine-readable
   iteration and cutback records, including the convergence measures and
   solver context already available at those points.
2. **Expose contact state at its actual sites.** When requested, record contact
   state across the supported face-to-face contact sites, alongside the
   associated faces/nodes and measures the formulation actually computes.
3. **Keep the data model formulation-extensible.** Define records around a
   contact site rather than assuming contact is always a node or an element.
   A formulation-specific adapter supplies its associations and available
   values; unsupported or unavailable values remain `unknown` or `null`.
4. **Make contact state inspectable in ParaView.** Export calculated site
   states as a separate contact-site dataset and time series. Keep the site
   values categorical and associated with the sites; do not interpolate them
   onto structural nodes as if they were nodal results.
5. **Preserve existing behavior and meaning.** Keep detailed recording
   opt-in, retain aggregate contact counts where supported, and do not change
   convergence controls or infer site/element/node counts from one another.

## Acceptance criteria

- A diagnostic-enabled build can write the nonlinear JSONL stream; detailed
  contact-site recording has a separate run-time switch and requires the JSONL
  output itself to be enabled as well.
- Supported face-to-face contact runs produce site records with iteration
  context, state, and available entity associations/measures. Unsupported
  formulations do not receive fabricated states.
- The study conversion wrapper emits a separate contact-site VTU/PVD series
  only when site records are present, with categorical status arrays and
  valid time-series references.
- Builds with diagnostics enabled and disabled remain valid, and enabling
  diagnostics does not change solver decisions.

## Explicit non-goals for this branch

- Automatically changing time increments, tolerances, contact parameters, or
  other solver controls to force convergence.
- Claiming that diagnostics can determine whether a model is physically valid
  or identify a unique cause of non-convergence.
- Implementing every contact formulation in this branch. Node-to-face and
  other formulations can be added through adapters while preserving the shared
  record semantics.
- Replacing all FRD output or treating the existing results JSON exporter as
  equivalent to iteration/contact diagnostics. Integration between those
  outputs can be considered separately.

## Longer-term direction

Once the observations are trustworthy and available across formulations,
future work can build higher-level reports that point users toward patterns
worth checking—for example, persistent contact-state switching, abrupt
cutbacks, or a small region dominating convergence behavior. Any such guidance
should distinguish measured facts from hypotheses and recommend checks rather
than silently modify the model or solver settings.
