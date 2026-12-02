# Outlier rejection

Outliers are tested against the weighted mean of the *other* observations of
the same reflection. Criteria are set by
[`REJECT`](../keywords/scaling.md#reject); the defaults are 6σ within I+ or I−
sets, and an adjusted 8σ between them.

The test is applied iteratively to each reflection.

**With two observations left**, for each observation \(I_{hl}\) compute

\[
\Delta_{hl} = \frac{I_{hl} - g_{hl}\,I_\mathrm{other}}
                   {\sqrt{\sigma(I_{hl})^2 + \left(g_{hl}\,\sigma(I_\mathrm{other})\right)^2}}
\]

where \(I_\mathrm{other}\) is the other observation. If either
\(|\Delta_{hl}| > \mathrm{sdrej2}\):

- in scaling, reject the reflection;
- in merging, keep both (`KEEP`, default), reject both (`REJECT`), reject the
  larger (`LARGER`) or reject the smaller (`SMALLER`).

**With three or more observations left**:

1. for each observation \(I_{hl}\), compute the weighted mean of all the others,
   \(\langle I\rangle_{n-1}\), and its σ, and the deviation
   \[
   \Delta_{hl} = \frac{I_{hl} - g_{hl}\,\langle I\rangle_{n-1}}
                      {\sqrt{\sigma(I_{hl})^2 + \left(g_{hl}\,\sigma(\langle I\rangle_{n-1})\right)^2}};
   \]
2. find the largest \(|\Delta_{hl}|\), and count the observations with
   \(\Delta_{hl} \ge 0\) (\(n_\mathrm{gt}\)) and with \(\Delta_{hl} < 0\)
   (\(n_\mathrm{lt}\));
3. if the largest \(|\Delta_{hl}| > \mathrm{sdrej}\), reject one observation:
    - if \(n_\mathrm{gt} = 1\) or \(n_\mathrm{lt} = 1\), one observation is a
      long way from the others, and it is rejected;
    - otherwise reject the one with the largest \(|\Delta_{hl}|\);
4. repeat from the beginning.

With `ANOMALOUS ON`, the test in merging is made within the I+ and I− sets
separately, and `REJECT ALL` adds a test across both; rejections from it are
flagged `@` in the ROGUES file.

## Outliers and Laue data

The weights in the mean vary systematically with wavelength and resolution in
Laue data, that is with 2θ, so the rejection rate does too. On one MaNDi
dataset it ran from 13.5 % at 2θ = 15–30° to 0.4 % at 90–105°. Under
`PROBE NEUTRON` the rejections are tabulated against 2θ so that this is
visible.

At low multiplicity, 4σ rejection truncates the deviation distribution and
gives χ² below 1. That is expected; do not loosen `REJECT` to chase χ² = 1. See
[Comparing runs](../guide/comparing-runs.md).
