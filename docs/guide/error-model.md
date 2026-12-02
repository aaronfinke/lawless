# Error model

The standard deviations from integration are rarely right. As in aimless, they
are corrected to

\[
\sigma' = \mathrm{SdFac}\,\sqrt{\sigma^2 + \mathrm{SdB}\,I + (\mathrm{SdAdd}\,I)^2}
\]

with the parameters refined so that the normalised deviations
\((I_{hl} - \langle I_h\rangle)/\sigma\) have unit spread over all intensity
ranges. See [`SDCORRECTION`](../keywords/scaling.md#sdcorrection) for the
options.

## Wavelength term (`SDLAMBDA`)

```
SDCORRECTION ... SDLAMBDA [<scale>]
```

All three terms above are functions of **intensity**. Laue data can carry a
variance component that depends on **wavelength** instead, which none of them
can represent. `SDLAMBDA` adds a wavelength factor:

\[
\sigma' = \mathrm{SdFac}\,\left(\frac{\lambda}{\lambda_\mathrm{ref}}\right)^{\mathrm{SdLam}}
\sqrt{\sigma^2 + \mathrm{SdB}\,I + (\mathrm{SdAdd}\,I)^2}
\]

`SdLam` is **fitted from the data**, one exponent per run. χ² is a variance
ratio, so scaling σ by \(F\) divides it by \(F^2\): with
\(\chi^2 \propto (\lambda/\lambda_\mathrm{ref})^m\) the exponent is \(m/2\), and
the constant part is left to `SdFac`. \(\lambda_\mathrm{ref}\) is
`LAUE NORMLAMREF`. The exponent is clamped to ±2.

The optional `<scale>` multiplies the fitted exponent and defaults to 1:
`SDLAMBDA 0` disables the term, `SDLAMBDA 0.5` applies half of it. It rarely
needs to be changed.

### How it is fitted

- from **scaled** intensities throughout. For Laue data the scale is itself a
  strong function of wavelength, so mixing scaled and unscaled intensities
  would manufacture exactly the trend the term then "corrects";
- **within resolution bins.** Wavelength and resolution are correlated in Laue
  data, and χ² has a resolution trend of its own, so a raw slope against
  wavelength would absorb part of it;
- **after** merge-stage outlier rejection, so it describes the data that will
  actually be merged;
- from the deviation of each observation from the mean of its **other** mates.

### When to use it

Use it when χ² shows a trend against wavelength that the scale model cannot
remove. It is self-limiting: on a dataset with no wavelength trend it fits
exponents near zero and does nothing.

| dataset | residual | fitted exponents | outcome |
|---|---|---|---|
| dMPro-KB5 (C2, 15 packs, mult. 3.4) | flat | −0.04 to +0.11 | χ² vs λ unchanged to 2 d.p. |
| CuZnSOD (P6₅22, 10 packs, mult. 11.5) | +0.23 across the band | 0.12 to 0.35 | χ² vs λ flattened to −0.02 |

!!! tip "Check it is a variance, not a bias"
    Before trusting it on a new dataset, plot the mean of
    \(I/\langle I\rangle_\text{mates}\) against λ alongside χ² against λ. If
    the *means* trend, the scaling is at fault, and inflating σ would hide it:
    fix the [wavelength normalisation](wavelength-normalisation.md) instead.
    Only if the means are flat and χ² trends does the error model own it.

Merging statistics barely move either way, since σ enters the merged mean only
through the weights. What improves is error estimates that mean what they say,
for refinement weights and resolution cuts.

Giving the intensity-only model a separate copy per run
(`SDCORRECTION REFINE INDIVIDUAL`) is not a substitute: on the data above it
sent SdFac and SdAdd to opposing extremes (they trade off directly) and trebled
the spread of χ² between packs. The missing ingredient is the *shape*, not the
granularity.

A single power law cannot represent a non-monotonic wavelength dependence, such
as a detector or bandpass edge.

## Do not chase χ² = 1

See [Comparing runs](comparing-runs.md). A χ² below 1 is the expected signature
of outlier rejection truncating the deviation distribution at low
multiplicity, and loosening rejection to reach 1 can badly damage CC½.
