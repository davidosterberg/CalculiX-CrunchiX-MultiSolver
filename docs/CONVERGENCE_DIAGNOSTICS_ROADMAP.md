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

- Nonlinear diagnostics are compiled into every build. The single run-time
  setting `NONLINEAR_DIAGNOSTICS=ON` enables iteration/cutback records and
  supported contact-site snapshots together; there is no separate
  contact-site switch. With the setting off, neither kind of record is written.
- Supported face-to-face contact runs produce site records with iteration
  context, state, and available entity associations/measures. Unsupported
  formulations do not receive fabricated states.
- The study conversion wrapper emits a separate contact-site VTU/PVD series
  only when site records are present, with categorical status arrays and
  valid time-series references.
- Diagnostics are compiled into every build; run-time recording can be enabled
  or disabled, and enabling it does not change solver decisions.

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

One candidate report is a recovery-pass contact-layout summary. Compare site
counts per slave element face between successive recovery increments, and
identify faces with the largest gains or losses. Where available, correlate
those faces with observed contact indicators such as open sites carrying
negative pressure or repeated state changes. Report the element/face IDs and
the measured evidence so users can inspect the region and decide whether mesh
refinement or contact-model review is warranted. Treat flagged faces as
diagnostic hotspots, not proof that an element is defective or the cause of
non-convergence. Site-count stability is a possible recovery-loop signal to
evaluate, not an established convergence criterion; changes in overlap and
triangulation can alter counts without demonstrating inadequate mechanical
convergence.

## Known limitation: pressure-ratio check with TIED contact

Historically, the end-of-step negative-pressure check was globally bypassed
when any face-to-face interaction used `PRESSURE-OVERCLOSURE=TIED`. The default
now filters TIED interaction elements out of the pressure extrema while
continuing the check for other face-to-face interactions. Decks that need the
old global behavior can specify `*COMPATIBILITY` / `VERSION=2.24`. The
frequency setting remains orthogonal to the eligible contact regions.
