# Wavelength normalisation

The measured intensity of a Laue reflection depends on the wavelength at which
it was recorded: through the incident spectrum, the wavelength dependence of
the detector efficiency, and of everything else in the beam. lawless absorbs
all of this into one empirical curve \(w(\lambda)\) in the
[scale model](scale-model.md), normalised so that

\[
w(\lambda_\mathrm{ref}) = 1
\]

where \(\lambda_\mathrm{ref}\) is set by `LAUE NORMLAMREF`. Choose a wavelength
near the centre of the band, where the data are strong.

Two parameterisations are offered. They are **mutually exclusive**: giving both
`NORMCHEBYSHEV` and `NORMGPR` is a fatal error.

| | Chebyshev (`NORMCHEBYSHEV`) | Gaussian process (`NORMGPR`) |
|---|---|---|
| form | polynomial in log space, up to 5 ranges | non-parametric, one range |
| fitting | refined jointly with the other scales | fitted once in a pre-pass, then held fixed |
| at sparse band edges | polynomial can diverge | held flat beyond the outermost data |
| uncertainty | none | posterior 1σ band |

**Which to use.** The GP is the better default: it follows structure that a
low-order polynomial cannot, and because it is fixed after its pre-pass it
cannot trade against the other scale terms. The Chebyshev polynomial is
preferable when you want the wavelength term refined together with everything
else, or when the band is narrow and smooth, as on most quasi-Laue reactor
instruments.

Either way, a wavelength column is required in the input; see
[Preparing the input file](../getting-started/input-files.md#the-wavelength-column).

## Chebyshev polynomial

```
LAUE NORMCHEBYSHEV <degree> <lam_min> <lam_max>
LAUE NORMLAMREF <lambda_ref>
```

The coefficients represent the *logarithm* of the scale as a Chebyshev
polynomial. With \(z\) mapping \([\lambda_\mathrm{min}, \lambda_\mathrm{max}]\)
onto \([-1, 1]\),

\[
z(\lambda) = \frac{2\lambda - \lambda_\mathrm{min} - \lambda_\mathrm{max}}{\lambda_\mathrm{max} - \lambda_\mathrm{min}},
\qquad
h(\lambda) = \sum_{k=0}^{N} a_k\,T_k(z),
\qquad
w(\lambda) = \exp\!\big(h(\lambda) - h(\lambda_\mathrm{ref})\big).
\]

The log parameterisation guarantees \(w > 0\) for any coefficients, so the
refinement cannot step into a negative or singular scale. Starting coefficients
are all zero, a flat spectrum.

- **Ranges.** Repeat `NORMCHEBYSHEV` for up to **5** wavelength ranges, each
  with its own degree and coefficients. Two ranges handle a discontinuity in the
  spectrum at their boundary. Ranges must not overlap; touching ends are
  allowed, and the first range wins at the shared point. Overlap,
  `lam_min >= lam_max` and a negative degree are fatal errors.
- **Outside every range**, \(w = 1\).
- **`NORMLAMREF` outside every range** gives a warning: the curve is then not
  normalised to 1 anywhere.
- **Refinement.** The coefficients are first refined alone, for 5 cycles, in a
  wavelength-only pre-pass, then jointly with the other scales. The log prints
  the pre-pass values as starting values; the table, XML and `LAMBDANORM.plt`
  show the final, refined curve.

## Gaussian process

```
LAUE NORMGPR <lam_min> <lam_max>
LAUE NORMLAMREF <lambda_ref>
```

A non-parametric alternative. The GP is fitted **once**, in a pre-pass,
directly from the data, and then applied as a **fixed** correction. It
contributes no parameters to the scale refinement.

### How the curve is fitted

1. **Samples.** For each reflection with at least two observations, each
   observation is compared with the mean of its symmetry mates, leaving itself
   out:
   \(\rho = I_\mathrm{obs}/\langle I\rangle_\text{other mates}\), at the
   observation's wavelength. Leaving the observation out avoids a self-bias at
   low multiplicity. Weak and negative intensities are kept: the ratio
   estimator handles them, and cutting them biases the curve at the edges of
   the spectrum.
2. **Iteration.** Sample-building is repeated 3 times, each time dividing the
   mates by the current \(w(\lambda)\) before averaging, so that their mean is
   free of the wavelength response. It typically converges by the second pass.
3. **Bins.** The samples, sorted by wavelength, are grouped into bins of
   roughly equal count (`NORMGPRBINS`, default 50), with a cap on each bin's
   width in \(\log\lambda\) so that the sparse tails do not collapse into one
   very wide bin. Each bin gives one training point: a weighted ratio
   \(r = \sum u\rho / \sum u\) with a sandwich variance, fitted as \(\log r\).
4. **Fit.** A GP with a constant mean and a squared-exponential (or Matérn-3/2)
   kernel is fitted to the bins in the coordinate \(x = \log\lambda\), where the
   response is close to stationary: a Laue spectrum typically rises steeply at
   short wavelength and is broad and flat at long wavelength. The length scale,
   signal amplitude and a noise-inflation factor on the bin variances are
   chosen together by maximising the log marginal likelihood.
5. **Lookup.** The posterior mean is tabulated on a dense grid, and **held
   constant beyond the outermost training points**, so the curve cannot run
   away where there are no data. The posterior standard deviation keeps
   widening there, showing that the extremes are unsupported.

\[
w(\lambda) = \exp\!\big(g(\lambda) - g(\lambda_\mathrm{ref})\big)
\]

where \(g\) is the posterior mean. Outside `[lam_min, lam_max]`, or if the fit
was skipped for lack of data, \(w = 1\).

### Sample weights

```
LAUE NORMGPRWEIGHT EXPECTED | MEASURED      (default EXPECTED)
```

Each sample is weighted by the mates' mean over the observation's variance.
Where σ grows with I (counting statistics), an observation that came out low by
chance also has a small measured σ. Weighting by the *measured* σ then favours
those observations, each bin becomes a harmonic mean biased low, and the curve
oscillates.

`EXPECTED` (the default) instead uses the variance the observation would have
had at the intensity the model predicts for it,

\[
\sigma_\mathrm{exp}^2 = \max(\sigma^2 - bI, 0) + b\,\max(I_\mathrm{pred}, 0),
\qquad I_\mathrm{pred} = w(\lambda)\,\langle I\rangle,
\]

so each observation keeps its own background term and only its counting term
is replaced. The slope \(b(\lambda)\) is fitted from the data in 8 wavelength
bins and printed in the log. Where σ does not depend on I, \(b = 0\) and the two
settings are the same. `MEASURED` restores the earlier behaviour.

On nine test datasets, `EXPECTED` was neutral to slightly better on real data
(CC½ within ±0.015, R-pim lower or equal on six of seven) and transformative on
simulated data with pure counting statistics (CC½ 0.39 → 0.95).

### Tuning

The defaults rarely need changing.

| keyword | default | when to change |
|---|---|---|
| `NORMGPRBINS <n>` | 50 | reduce if the log warns that the length scale is at the lower end of its search range (the fit is following noise) |
| `NORMGPRLENGTH <ℓ>` | optimised | fix the length scale, in Å. It is converted to \(\log\lambda\) units as \(\ell/\lambda_\mathrm{ref}\); the log reports both |
| `NORMGPRMATERN` | squared-exponential | a less smooth kernel, if the true curve has kinks |

`NORMGPRBINS` is a nominal count: the width cap can add a few bins in sparse
regions, so the log may report slightly more training bins. Fewer bins is the
lever if a fit looks too free.

A warning is printed if the length scale lands at either end of its search
range, or if the noise inflation lands at its upper limit. The latter happens
on DIALS profile-fitted data, where σ² grows faster than I; it flags the
behaviour and is not by itself a failure.

### Per-run residual curves

```
LAUE NORMGPRPERRUN
```

!!! warning "Experimental"
    This has not yet been exercised on a dataset with real per-run spectral
    drift.

If the incident spectrum drifts between runs, one global curve is a
compromise. `NORMGPRPERRUN` fits each run an additional *residual* curve, so
that

\[
w(\lambda, \text{run}) = w_\mathrm{global}(\lambda) \times w_\mathrm{run}(\lambda).
\]

The global curve carries the large spectral shape using all the data, and each
run only has to explain its departure from it. A run with no departure fits flat
at 1, and a run with too few samples falls back to the global curve. The
samples for a run are its own observations, compared with mates from any run,
so the residual is relative to the consensus.

**Reading a null result.** Compare each run's signal amplitude `sigma_f` in the
log with the global one. A per-run value two or more orders of magnitude
smaller means there is no per-run drift to correct — a real answer, not a
failed fit. Note also that this corrects *means*: a per-run wavelength effect
that increases the *scatter* will fit flat, and no wavelength normalisation can
absorb it. For that, see [`SDLAMBDA`](error-model.md#wavelength-term-sdlambda).

### Why these choices

An earlier implementation produced strongly oscillating curves. The marginal
likelihood pinned the length scale at the bottom of its range, interpolating
the bin means. Two causes were found and fixed:

- **The noise was underestimated**, by up to 25×: with \(1/\sigma^2\) weights
  the effective sample size of a bin is several times smaller than its count.
  The ratio estimator with a sandwich variance, and the noise-inflation factor,
  fix this.
- **A stationary kernel in λ cannot fit both ends of the spectrum.** Following
  the steep short-wavelength rise forced a short length scale everywhere.
  Fitting in \(\log\lambda\) fixes this.

On held-out data (fit on a random half of the observations, scored against
bins from the other half), χ²/n fell from 4.34 for the original fit to 2.22.
The original fit gave a slightly *lower* R-merge (0.218 against 0.226), which is
what overfitting looks like: R-factors reward a curve that absorbs random
variation. On the same data the GP matches the Chebyshev fit (R-merge 0.226
against 0.224, R-meas 0.276 for both) while staying flat where the polynomial
diverges at long wavelength.

## Output

The fitted curve is reported:

- in the **log**, as a table of \(w(\lambda)\) and an ASCII plot, with the
  reference wavelength marked. For the GP the log also gives the kernel, length
  scale (in \(\log\lambda\) units and in Å at \(\lambda_\mathrm{ref}\)),
  \(\sigma_f\), noise inflation and number of training bins, and a one-line
  summary of each fit pass;
- in **XMLOUT**, as a `<WavelengthNormalisation>` (Chebyshev) or
  `<WavelengthNormalisationGPR>` block, with 21 sampled points (and, for the
  GP, their uncertainties);
- in **`LAMBDANORM.plt`**, a self-contained gnuplot script. Open it with
  `gnuplot -p LAMBDANORM.plt`.

For the GP, `LAMBDANORM.plt` draws the curve with its 1σ band and the
**binned observations it was fitted to**, as points with error bars. The bins
are the diagnostic that matters: the curve should follow them without chasing
individual points.

For the Chebyshev fit there is no uncertainty band. Each range is drawn across
the whole wavelength domain in its own colour: solid where it is used, dashed
where its polynomial is extrapolated (and not used). Divergent extrapolations
are clipped.

## Applying only the normalisation

`LAMBDAONLY` fits and applies the wavelength normalisation and nothing else:
no primary, B-factor, secondary or detector scales, and no outlier rejection at
any stage. Useful for isolating the wavelength term, or for preparing data for a
program that will do its own scaling. See
[`LAMBDAONLY`](../keywords/laue.md#lambdaonly).
