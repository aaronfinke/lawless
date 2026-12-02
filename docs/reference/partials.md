# Partially recorded reflections

Partials are a feature of rotation data. Stationary Laue exposures have none.

In the input file, partials are flagged with `M = 1` in the `M/ISYM` column and
have a calculated fraction in `FRACTIONCALC`. Data from Mosflm also have an
`MPART` column enumerating the parts: for a reflection predicted over 3 images,
the parts are labelled 301, 302, 303, which allows a check that all were found.
`MPART = 10` marks partials already summed in Mosflm.

Partials may be **summed** (the default) or **scaled**, as set by
[`PARTIALS`](../keywords/scaling.md#partials).

## Summed partials

All the parts are summed, after applying scales, to give the total intensity,
provided some checks pass. The number of reflections failing them is printed:
make sure you are not losing too many.

1. **`CHECK`** (default when there is an `MPART` column): the `MPART` flags are
   examined. If they are consistent, the sum is accepted. If not (quite
   common), the total fraction is checked (`TEST`). `NOCHECK` switches this
   off.
2. **`TEST <lower> <upper>`** (default 0.95, 1.05): the sum is accepted if the
   total fraction, the sum of `FRACTIONCALC`, lies between the limits.
3. **`CORRECT <minimum_fraction>`** (default 0.95): a sum whose total fraction
   lies between `minimum_fraction` and `lower` is scaled up by the inverse
   total fraction. This also works for a single unmatched partial. It relies on
   accurate `FRACTIONCALC` values, so beware.
4. **`GAP [<maxgap>]`** (not recommended): partials with a gap are accepted,
   e.g. one over 3 parts with the middle one missing. `GAP` implies `TEST` and
   `NOCHECK`; `CORRECT` may also be set.

Examples:

| command | effect |
|---|---|
| `PARTIALS TEST 1.2 1.2 CORRECT 0.5` | scale up all partials with total fraction between 0.5 and 1.2 |
| `PARTIALS TEST 0.95 1.05` | accept sums between 0.95 and 1.05, no scaling |
| `PARTIALS TEST 0.95 1.05 CORRECT 0.4` | accept sums between 0.95 and 1.05, and scale up those between 0.4 and 0.95 |

## Scaled partials

Each partial observation is scaled up independently by its inverse
`FRACTIONCALC`, provided the fraction exceeds a minimum (default 0.5). This
works well only if the calculated fractions are accurate, which they usually
are not.
