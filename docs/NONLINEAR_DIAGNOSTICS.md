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

## Record format and interpretation

Each line is a JSON object with `schema` and `schema_version`. `event` is
currently `metadata`, `iteration`, or `cutback`. Iteration records identify
the step, increment, attempt, Newton iteration, time, and increment time.
They include the Euclidean norm of the assembled equation residual and the
maximum displacement correction used by the existing convergence checks.
`line_search_factor` is the factor used by face-to-face penalty contact (1.0
when no line search was applied).

Contact spring count and the solver's active-set-changed flag are recorded as
additional context. They are **not** presented as open/sticking/sliding
counts or as an exact number of contact state changes. Metrics not yet
available from a given solver/contact formulation are emitted as JSON `null`,
not estimated from the spring count. In particular, the linear-solver
residual norm, contact state breakdown, and maximum penetration require
additional formulation-level instrumentation before they can be reported
reliably.

Cutback records include an explicit reason and old/new increment sizes. These
are diagnostic observations only; enabling output does not change solver
decisions.
