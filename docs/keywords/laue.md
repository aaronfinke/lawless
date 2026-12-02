# Laue and neutron keywords

Keywords new to lawless. All of them are optional: without them lawless
behaves as aimless. Like all keywords, only the first four characters of each
are significant, and each keyword with its sub-keywords must be on one line.

## LAUE

```
LAUE NORMCHEBYSHEV <degree> <lam_min> <lam_max>
LAUE NORMLAMREF    <lambda_ref>
LAUE NORMGPR       <lam_min> <lam_max>
LAUE NORMGPRLENGTH <lengthscale>
LAUE NORMGPRBINS   <nbins>
LAUE NORMGPRMATERN
LAUE NORMGPRPERRUN
LAUE NORMGPRWEIGHT EXPECTED | MEASURED
```

Enables Laue wavelength normalisation, \(w(\lambda)\) in the scale model. Each
sub-keyword may be given on its own `LAUE` line, or several on one line. See
[Wavelength normalisation](../guide/wavelength-normalisation.md) for the
method.

| sub-keyword | meaning |
|---|---|
| `NORMCHEBYSHEV <degree> <lam_min> <lam_max>` | add a wavelength range fitted by a Chebyshev polynomial (in log space) of the given degree. Repeat for up to 5 non-overlapping ranges; touching ends are allowed. |
| `NORMLAMREF <lambda_ref>` | reference wavelength, at which \(w = 1\) by definition. Choose one near the centre of the band, where the data are strong. Shared by both methods, and also the reference for `SDLAMBDA`. |
| `NORMGPR <lam_min> <lam_max>` | fit the normalisation as a Gaussian process over this range instead. Values ≤ 0 take the limits from the data. |
| `NORMGPRLENGTH <lengthscale>` | fix the GP length scale, in Å. Omit (or give ≤ 0) to optimise it by marginal likelihood. |
| `NORMGPRBINS <nbins>` | nominal number of wavelength bins in the GP training set. Default **50**. Reduce it if the log warns that the length scale has reached its lower search limit. |
| `NORMGPRMATERN` | use a Matérn-3/2 kernel instead of the default squared-exponential. Less smooth; appropriate if the true curve has kinks. |
| `NORMGPRPERRUN` | **Experimental.** After the global GP fit, fit a residual \(w(\lambda)\) for each run. Use only when runs are expected to differ spectrally; on a stable source the per-run curves come out flat. |
| `NORMGPRWEIGHT EXPECTED \| MEASURED` | weight the GP training samples by the variance expected at the model intensity (default) or by the measured σ. See [Sample weights](../guide/wavelength-normalisation.md#sample-weights). |

`NORMCHEBYSHEV` and `NORMGPR` are mutually exclusive; giving both is a fatal
error. So are overlapping Chebyshev ranges, `lam_min >= lam_max`, and a
negative degree.

**A per-observation wavelength column in HKLIN is required**: `LAMBDA`, `LAM`
or `WAVELENGTH`, case-insensitive. See
[Preparing the input file](../getting-started/input-files.md#the-wavelength-column).

## LAMBDAONLY

```
LAMBDAONLY
```

Fit and apply the wavelength normalisation only: no primary scales, no
B-factors, no secondary or detector correction, and no outlier rejection at any
stage. The SD-correction refinement is also switched off unless
`SDCORRECTION REFINE` is given explicitly. `SCALES CONSTANT` is not needed.

With `NORMCHEBYSHEV` the coefficients are refined for the full
`REFINE CYCLES`. All observations are kept, and `SCALEUSED` in the unmerged
output is purely the wavelength scale.

Useful for isolating the wavelength term, or for preparing data for a program
that will do its own scaling.

```
LAMBDAONLY
LAUE NORMCHEBYSHEV 9 2.8 3.8
LAUE NORMLAMREF 3.2
OUTPUT UNMERGED
```

## LORENTZ

```
LORENTZ [<p>]
```

Apply the Laue Lorentz correction \(I' = I\sin^2\theta/\lambda^p\) to `I`,
`SIGI` and the profile-fitted pair on input, before anything else. The bare
keyword sets \(p = 0\) (geometric Laue factor); `LORENTZ 4` is the
time-of-flight convention. Off unless given. Anything after the number (or a
word in its place) is a syntax error. See
[Lorentz correction](../guide/lorentz.md).

## PROBE

```
PROBE NEUTRON | XRAY [TOF | QUASILAUE]
```

Radiation type and instrument class. Default `XRAY`; for `NEUTRON` the
instrument class defaults to `TOF`. `PROBE NEUTRON` switches `ANOMALOUS` off
(and stops it being switched on automatically), sets the polarisation factor to
zero, makes `SCALES BATCH` the default, rewords radiation-damage and anomalous
reports, and reports outlier rejections against 2θ. Every change is printed in
the log and can be overridden. `QUASILAUE` warns that harmonic deconvolution is
not implemented. See [Neutron data](../guide/neutrons.md).

## SDCORRECTION SDLAMBDA

```
SDCORRECTION ... SDLAMBDA [<scale>]
```

Add a fitted wavelength factor \((\lambda/\lambda_\mathrm{ref})^{\mathrm{SdLam}}\)
to the SD correction, one exponent per run, clamped to ±2. \(\lambda_\mathrm{ref}\)
is `LAUE NORMLAMREF`. The optional `<scale>` multiplies the fitted exponent
(default 1; `0` disables the term). See
[Error model](../guide/error-model.md#wavelength-term-sdlambda), and
[`SDCORRECTION`](scaling.md#sdcorrection) for the other sub-keywords.

## Changed defaults of inherited keywords

| keyword | change |
|---|---|
| [`SCALES`](scaling.md#scales) | under `PROBE NEUTRON`, `BATCH` is the default primary-scale mode when no mode is given. A run with a single batch gets one scale for the run. |
| [`ANOMALOUS`](scaling.md#anomalous) | under `PROBE NEUTRON`, off, and the automatic switch-on is disabled |
| [`PLOT`](files.md#plot) | adds `[NO]GNUPLOT`: gnuplot `.plt` copies of the plot files, and `LAMBDANORM.plt` |
