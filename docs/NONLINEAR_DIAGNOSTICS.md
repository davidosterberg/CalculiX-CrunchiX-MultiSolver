# Nonlinear iteration diagnostics

Nonlinear diagnostics are optional at both build and run time. They write
JSON Lines (`.jsonl`) so records can be consumed while a job is still running
and remain useful if the solve exits early.

## Enable

For the repository's CMake build, compile with:

```text
-DCCX_ENABLE_NONLINEAR_DIAGNOSTICS=ON
```

The upstream CMake build accepts the same option. The default is `OFF`; the
diagnostic call sites are compiled out in that configuration.

In a diagnostic-enabled binary, set `CCX_NONLINEAR_DIAGNOSTICS` to `1` or `on`
to write `<jobname>.nldiag.jsonl` in the working directory, or set it to an
explicit output path. An unset, empty, `0`, or `off` value disables output.

To additionally store face-to-face contact-site snapshots in that JSONL file,
set `CCX_NONLINEAR_DIAGNOSTICS_CONTACT_SITES=1` (also accepts `on`, `true`, or
`yes`). This option is independent of the output-path option above: both must
be enabled. It writes one `contact_site` record per site at each nonlinear
iteration and can substantially increase output size. Site IDs are the solver's
slave integration-point indices; face-to-face records include the slave and
projected master face associations, gap, available pressure and friction data.
Unavailable quantities are JSON `null`. The shared record model distinguishes
contact status from friction status so other formulations can provide the
fields they support without changing the schema.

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

Each line is a JSON object with `schema` and `schema_version`. `event` is
currently `metadata`, `iteration`, `cutback`, `pressure_recovery`, or optional
`contact_site`.
Iteration records identify
the step, increment, attempt, Newton iteration, time, and increment time.
They include the Euclidean norm of the assembled equation residual and the
maximum displacement correction used by the existing convergence checks.
`line_search_factor` is the factor used by face-to-face penalty contact (1.0
when no line search was applied).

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

When contact-site recording is enabled, `contact_site` records carry the same
step/increment/attempt/iteration context. `contact_status` is `open`, `closed`,
or `unknown`; `friction_status` is `sticking`, `sliding`, `not_applicable`, or
`unknown`. Gap is signed along the solver's master-face normal. The current
face-to-face adapter provides site/face/node associations, contact position,
projected master position, gap, penalty pressure, and (where the friction
algorithm evaluates it) tangential slip and Coulomb trial/limit forces. The
adapter does not invent master associations for sites without a projection.

Cutback records include an explicit reason and old/new increment sizes. These
are diagnostic observations only; enabling output does not change solver
decisions.

`pressure_recovery` marks the provisional increment that triggered the
face-to-face negative-pressure recovery pass. It records the step,
provisional increment, measured extreme-pressure ratio, and trigger threshold.
The study ParaView converter uses this explicit event to keep matching
structural and contact-site frames out of the normal PVD and place them in
`*.provisional-debug.pvd` collections. When structural FRD frames cannot be
associated one-to-one with diagnostic increments, it does not guess their
identity from duplicate timestamps.

## Experimental solver controls

`*EXPERIMENTAL` is a temporary, explicitly unstable interface for evaluating
solver-behavior changes. Its settings may be renamed, change semantics, or be
removed at any time, without a deprecation period or backward-compatibility
guarantee. Do not rely on these settings in production decks or assume they
will be accepted by other CalculiX builds. Any experiment worth retaining
should be reviewed separately and moved to a stable, documented interface.

The opt-in `*EXPERIMENTAL` block accepts named settings, one per data line:

```text
*EXPERIMENTAL
PRESSURE_CHECK_FREQUENCY=EVERY_INCREMENT
```

`PRESSURE_CHECK_FREQUENCY` accepts `END_OF_STEP` (the default) or
`EVERY_INCREMENT`. The recovery threshold remains the solver's existing
`-0.05`; it is not currently configurable. A ratio below that threshold
requests a same-load recovery solve at the checked increment. Without a
frequency setting, the established endpoint-only check is used. Unknown names
and invalid values are input errors.
With no block or no frequency setting, the default is `END_OF_STEP`. This is an
experimental solver control (not merely extra logging); compare results and convergence
carefully, and do not treat successful completion as physical validation.
