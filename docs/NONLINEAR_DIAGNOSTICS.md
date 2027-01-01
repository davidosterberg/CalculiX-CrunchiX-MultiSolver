# Nonlinear iteration diagnostics

Nonlinear diagnostic support is compiled into every build. JSONL recording is
opt-in at run time, so users can enable it for investigative runs without
changing the solver's numerical path. Records can be consumed while a job is
still running and remain useful if the solve exits early.

In the Enhanced integration build, native-shell assembly failures which
request an early cutback go directly to the existing convergence/cutback
handler. They do not emit a normal iteration residual record for an assembly
that did not reach the solve. Missing iteration records on that path are not
zero residuals or evidence of convergence.

## Enable

Enable nonlinear diagnostics in the input deck with:

```text
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS=ON
```

The setting defaults to `OFF`. When enabled, iteration/cutback records and
supported face-to-face contact-site snapshots are written together.
Contact-site recording is not a separate
switch: enabling nonlinear diagnostics automatically includes one contact-site
snapshot per increment attempt, using the latest available state for each site
at the end of that attempt. Unlike iteration/cutback diagnostics, site records
are not emitted at each Newton iteration. This reduces output size while
retaining site-level details. Site IDs are the solver's slave
integration-point indices; face-to-face records include the slave and
projected master face associations, gap, available pressure and friction data.
Unavailable quantities are JSON `null`. The shared record model distinguishes
contact status from friction status so other formulations can provide the
fields they support without changing the schema.

When run-time diagnostics are `OFF`, diagnostic-only residual-norm calculation
and contact-state counting are skipped, and contact-site hooks return without
recording or allocating site data. This avoids the main per-iteration and
per-site bookkeeping overhead in the solver executable.

Output is written to `<jobname>.nldiag.jsonl` in the solver working directory.

For focused Newton linearization investigations, full equation vectors and
state snapshots can be enabled separately:

```text
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS=ON
NONLINEAR_DIAGNOSTIC_VECTORS=ON
```

This writes `<jobname>.nldiag_vectors.jsonl` as a separate, potentially large
sidecar. A `correction` record contains the pre-correction field, the active
equation-to-global-DOF map, and the Newton correction after the configured
Newton relaxation (before any later contact line-search scaling). An
`assembled_residual` record contains the trial field, equation residual, and
the assembled `external_force` and `internal_force` equation vectors (before
the mortar-contact residual adjustment). Both carry step, increment, attempt,
and iteration identifiers. `field_stride` and `node_count` describe the
flattened solver field arrays; `equation_dofs` maps equation-vector entries to
one-based flattened global DOFs. Vector capture requires
`NONLINEAR_DIAGNOSTICS=ON` and defaults to off. It only writes data; it does not
alter convergence decisions or solver updates.

## Displacement snapshots at nonlinear iterations

CalculiX also has a built-in opt-in output request for displacement snapshots
at nonlinear iterations:

```text
*NODE FILE, LASTITERATIONS
U
```

It writes `ResultsForLastIterations.frd` in the solver working directory. The
file contains the displacement field at each recorded iteration, but is reset
when the step or increment changes; therefore it retains only the iterations
from the most recently visited increment. For a one-increment step this gives
the complete iteration sequence for that step. The frames are unconverged
Newton iterates (except the final one), not physical time-history results;
`ccx2paraview` can convert the FRD for visualization. This is separate from
the nonlinear JSONL diagnostics above and does not alter convergence behavior.

## Record format and interpretation

Each line in the primary diagnostics file is a JSON object with `schema` and
`schema_version`. `event` is currently `metadata`, `iteration`, `cutback`,
`pressure_recovery`, `newton_correction`, or optional `contact_site`. The
separate vector sidecar has its own `ccx-newton-vector-diagnostics` schema and
uses `correction` and `assembled_residual` phases.
Iteration records identify
the step, increment, attempt, Newton iteration, time, and increment time.
They include the Euclidean norm of the assembled equation residual and the
maximum displacement correction used by the existing convergence checks.
`line_search_factor` is the factor used by face-to-face penalty contact (1.0
when no line search was applied).
The optional `newton_correction` event records the configured relaxation factor
and the L2 norms of the unrelaxed Newton correction split into translation and
rotation components. It uses the same step, increment, attempt, and
Newton-iteration context as the corresponding iteration record.
For `mortar=1`, `pressure_ratio` is the minimum signed normal pressure divided
by the maximum signed normal pressure over eligible generated face-to-face
contact elements:

```text
pressure_ratio = minimum_pressure / maximum_pressure
```

The extrema are taken from the contact elements' normal-pressure stress value;
the minimum and maximum start at zero. In the corrected behavior, TIED
interaction elements are excluded, but all eligible elements are included
regardless of their open/closed contact status. `pressure_ratio_contact_elements`
is the number of generated contact elements included. Both fields are `null`
when no eligible elements exist or the formulation does not provide this
measure. `*COMPATIBILITY, VERSION=2.24` retains the historical global check
behavior.

A negative ratio means at least one included pressure is tensile while another
is compressive. For example, `-0.05` means the most negative pressure is 5% of
the largest positive pressure in magnitude; the default recovery threshold is
`-0.05`, and recovery is triggered when the ratio is below it at a configured
check point. This scalar is a trigger heuristic, not a contact-quality or
convergence criterion: it does not distinguish an open-site tensile penalty
value from an undesirable closed-contact state. In particular, CalculiX
reduces `PRESSURE-OVERCLOSURE=HARD` to linear behavior, whose penalty law can
produce negative pressure at positive clearance (open contact). A negative
ratio therefore does not alone imply physical adhesion or establish that a
result is unusable.

The per-iteration `pressure_ratio` is observational; recording it each Newton
iteration does not change the configured check frequency or when recovery can
be triggered.

Contact spring count and the solver's active-set-changed flag are recorded as
additional context. For frictional `mortar=1` face-to-face penalty contact,
`contact.open`, `contact.sticking`, and `contact.sliding` count unique slave
contact integration points for the current Newton iteration. Open is based on
the current projected gap; sticking/sliding use the solver's Coulomb trial-force
decision. Repeated force evaluations overwrite a point's state rather than
incrementing the count. These counts do not represent the number of contact
springs or contact surface nodes. Other formulations, and iterations with no
classifiable frictional points, emit JSON `null` for these fields. The
linear-solver residual norm and maximum penetration remain unavailable and are
also emitted as `null`; state changes remain a solver Boolean flag rather than
an exact count.

When contact-site recording is enabled, `contact_site` records carry the
step/increment/attempt context and the final Newton iteration number for that
attempt. `contact_status` is `open`, `closed`,
or `unknown`; `friction_status` is `sticking`, `sliding`, `not_applicable`, or
`unknown`. Gap is signed along the solver's master-face normal. The current
face-to-face adapter provides site/face/node associations, contact position,
projected master position, gap, penalty pressure, and (where the friction
algorithm evaluates it) tangential slip and Coulomb trial/limit forces. The
adapter does not invent master associations for sites without a projection.

Cutback records include an explicit reason and old/new increment sizes. These
are diagnostic observations only; enabling output does not change solver
decisions.

`pressure_recovery` marks a provisional increment whose pressure ratio
triggered a face-to-face recovery pass. It records the step, provisional
increment, one-based `recovery_pass`, measured ratio, and trigger threshold.
The event records the trigger, not whether the appended recovery increment
cleared the threshold. When the configured recovery cap is greater than one,
the next completed pass can trigger another recovery. Use subsequent events
and per-iteration `pressure_ratio` values to follow the sequence.
The study ParaView converter uses this explicit event to keep matching
structural and contact-site frames out of the normal PVD and place them in
`*.provisional-debug.pvd` collections. When structural FRD frames cannot be
associated one-to-one with diagnostic increments, it does not guess their
identity from duplicate timestamps.

### Pressure-ratio scope with TIED pressure-overclosure

Historically, the negative-pressure ratio and its recovery decision were
suppressed for the entire model if any face-to-face contact pair uses
`PRESSURE-OVERCLOSURE=TIED`. `src/checktruecontact.f` sets the shared
`itruecontact` flag to false on finding a tied contact, and the end-of-step
ratio report/recovery in `src/nonlingeo.c` was gated on that flag. This also
suppressed the check for separate, non-TIED frictional contact pairs. TIED
contact can carry tensile
pressure by design, but that does not make tensile pressure in an unrelated
frictional interface acceptable or checked. Therefore, a missing ratio report
or `pressure_recovery` event in a model containing TIED contact is **not**
evidence that its other contact pairs passed the ratio criterion.

The default behavior now scopes the ratio to generated face-to-face contact
elements by their interaction material: elements using the TIED
pressure-overclosure law are excluded before the minimum and maximum pressures
are computed, while unrelated contact interactions remain eligible. The
existing threshold and frequency are unchanged. If a model has no eligible
elements, no ratio/recovery decision is made.

For legacy behavior, a deck may request:

```text
*COMPATIBILITY
VERSION=2.24
```

This restores the historical global `itruecontact` gate and includes all
generated contact elements in the ratio. Outside the contact checks, the same
setting makes `*DISTRIBUTING COUPLING` default to the translation-only
`DOF=3` (see the README section on distributing couplings). Unsupported or malformed
compatibility versions are rejected. `PRESSURE_CHECK_FREQUENCY` controls only
when a ratio check is attempted; it does not change the eligible regions.

## Experimental solver controls

`*EXPERIMENTAL` is a temporary, explicitly unstable interface for evaluating
solver-behavior changes. Its settings may be renamed, change semantics, or be
removed at any time, without a deprecation period or backward-compatibility
guarantee. Do not rely on these settings in production decks or assume they
will be accepted by other CalculiX builds. Any experiment worth retaining
should be reviewed separately and moved to a stable, documented interface.

The opt-in `*EXPERIMENTAL` block accepts named settings, one per data line.
For example, to enable diagnostics and allow three total recovery passes:

```text
*EXPERIMENTAL
NONLINEAR_DIAGNOSTICS=ON
MAX_PRESSURE_RECOVERY_INCREMENTS=3
```

`PRESSURE_CHECK_FREQUENCY` accepts `END_OF_STEP` (the default) or
`EVERY_INCREMENT`. The recovery threshold remains the solver's existing
`-0.05`; it is not currently configurable. A ratio below that threshold
requests a same-load recovery solve at the checked increment. The recovery
pass cap accepts an integer from 1 to 100 and defaults to 1, preserving the
established single-pass behavior. Without a
frequency setting, the established endpoint-only check is used. Unknown names
and invalid values are input errors.
With no block or no frequency setting, the default is `END_OF_STEP`. This is an
experimental solver control (not merely extra logging); compare results and convergence
carefully, and do not treat successful completion as physical validation.

`MEMORY_LOG` accepts `ON` or `OFF` (the default) and works for all procedures. It
adds a memory table to the log file; see section 6a of `CHANGES_VS_CCX.md`.

`NEWTON_RELAXATION_FACTOR` accepts a number in `(0,1]` and defaults to `1.0`.
It multiplies each solved mechanical Newton correction before applying it;
`1.0` is the unmodified Newton update, while smaller values under-relax it.
Thermal corrections are not scaled. This changes the solver's numerical path
and may affect convergence or cutbacks. When diagnostics are enabled, a
`newton_correction` JSONL event records the factor and the unrelaxed translation
and rotation correction norms for each iteration.
