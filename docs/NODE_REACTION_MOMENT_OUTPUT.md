# Nodal reaction-moment output

Use `RM` under `*NODE PRINT` to write the three rotational reaction components
to the `.dat` file. The components correspond to rotational degrees of freedom
4–6 (`mx`, `my`, `mz`), using the same local/global coordinate handling as
`RF`.

```text
*NODE PRINT,NSET=TIP,TOTALS=YES
RM
```

The per-node values are printed for nodes in the selected set. `TOTALS=YES`
prints those values plus their component-wise sum; `TOTALS=ONLY` prints only
the sum. The sum is the sum of nodal rotational reaction components, not a
force-plus-couple moment about a user-selected reference point.

For models without rotational degrees of freedom, the three components are
zero. This output is currently supported for `*NODE PRINT` (`.dat`); `RM` is
not yet a `*NODE FILE`/FRD output variable.
