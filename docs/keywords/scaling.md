# Scaling and merging keywords

Keywords inherited from aimless. Only the first four characters of each keyword
are significant, and each keyword with its sub-keywords must be on one line.
Where lawless changes a default, it says so.

## RUN

```
RUN <Nrun> BATCH <b1> TO <b2>
```

Define a run. `Nrun` is an arbitrary integer label (not necessarily 1, 2,
3 …). A run is a set of reflections which share a set of scale factors:
typically a continuous rotation about a single axis, or for Laue data a set of
exposures from one crystal setting. A run may be defined by several `RUN`
commands.

If no `RUN` command is given, runs are assigned automatically, with breaks at
discontinuities in dataset, batch number or φ. If any `RUN` is given, all
batches not explicitly assigned are excluded.

## SCALES

```
SCALES [RUN <run>] [ROTATION <Nscales> | SPACING <delta>] [BATCH] [CONSTANT]
       [BFACTOR ON | OFF] [BROTATION <Ntime> | SPACING <delta_time>]
       [SECONDARY [<Lmax>]] [ABSORPTION [<Lmax>]] [POLE <h|k|l>]
       [TILE <NtileX> <NtileY> [CCD]] [NOTILE]
```

Define the scaling model. A layout may be given for all runs (no `RUN`), then
overridden for particular runs by further `SCALES` commands. The default is

```
SCALES ROTATION SPACING 5 SECONDARY 4 BFACTOR ON BROTATION SPACING 20
```

| sub-keyword | meaning |
|---|---|
| `RUN <run>` | the run this command applies to; it must already be defined. Without it, the command applies to all runs. |
| `ROTATION <Nscales>` / `SPACING <delta>` | scale factors along the rotation axis (primary beam), as a number of scales or as an interval on rotation [default `SPACING 5`] |
| `BATCH` | one scale per batch, no interpolation along rotation. Compulsory if there is no `ROT` column; otherwise `ROTATION` is preferred for rotation data. May be very slow with many batches. **Default under `PROBE NEUTRON`.** |
| `CONSTANT` | one scale for each run (equivalent to `ROTATION 1`) |
| `BFACTOR ON \| OFF` | relative B-factors on or off [default `ON`] |
| `BROTATION <Ntime>` / `SPACING <delta_time>` | number of B-factors, or the interval on "time". Usually no time is in the input file and rotation is used as its proxy [default `SPACING 20`] |
| `SECONDARY [<Lmax>]` | secondary-beam (absorption) correction as spherical harmonics up to order `Lmax` in the camera spindle frame [default 4]. Parameters grow as \((L_\mathrm{max}+1)^2\), so use the minimum order needed (4–6). Restrain with `TIE SURFACE` [default 0.001]. `Lmax = 0` switches it off. |
| `ABSORPTION [<Lmax>]` | as `SECONDARY`, but in the crystal frame, about `POLE`. Not substantially different in most cases; may be preferred if data come from several settings of the same crystal and should share one absorption surface (strictly valid only if the beam is larger than the crystal). |
| `POLE <h\|k\|l>` | polar axis for `ABSORPTION`. Defaults to the axis closest to the spindle (if known), otherwise l (k for monoclinic). |
| `TILE <NtileX> <NtileY> [CCD]` | detector scale per tile, for tiled CCD detectors whose corners underestimate intensities (see [Scaling algorithm](../reference/scaling-algorithm.md#ccd-tile-correction)). Activated automatically for 3×3 CCDs (3072×3072 pixels). Restrained by `TIE TILE`. |
| `NOTILE` | switch off the automatic `TILE 3 3` |

Both `SECONDARY` and `ABSORPTION` need a valid orientation in the batch
headers: see
[Preparing the input file](../getting-started/input-files.md#orientation-for-absorption-corrections).

Under `PROBE NEUTRON` a specification that does not choose a mode
(`BATCH`, `ROTATION`, `SPACING`, `BROTATION` or `CONSTANT`) uses `BATCH`. A run
with only one batch is then given one scale and B for the run, as `CONSTANT`.

## SDCORRECTION

```
SDCORRECTION [[NO]REFINE] [INDIVIDUAL | SAME] [FIXSDB]
             [RUN <run>] [FULL | PARTIAL] <SdFac> [<SdB>] <SdAdd> [DAMP <dampfactor>]
             [SIMILAR [<sd1> <sd2> <sd3>]]
             [[NO]TIE SdFac | SdB | SdAdd <target> <SDtarget>]
             [SAMPLESD]
             [SDLAMBDA [<scale>]]
```

Corrections to the input standard deviations:

\[
\sigma' = \mathrm{SdFac}\,\sqrt{\sigma^2 + \mathrm{SdB}\,I_{hl} + (\mathrm{SdAdd}\,I_{hl})^2}
\]

(`SdB` may be omitted in the input). The default is
`SDCORRECTION REFINE INDIVIDUAL`; if explicit values are given, the default
becomes `NOREFINE`.

`REFINE` refines the parameters to make the SD of the distribution of
normalised deviations \((I_{hl} - \langle I\rangle)/\sigma\) equal to 1 over
all intensity ranges. The residual minimised is
\(\sum w(1 - \mathrm{SD})^2\) plus the restraint residual.

| sub-keyword | meaning |
|---|---|
| `SAME` | the same parameters for all runs; different for fulls and partials |
| `INDIVIDUAL` | different parameters for each run, fulls and partials [default] |
| `FIXSDB` | fix `SdB` in the refinement (it usually seems best to let it refine, though it has no obvious physical meaning) |
| `RUN <run>` | run for which values are given; it must already be defined. Without it, values apply to all runs. |
| `FULL`, `PARTIAL` | separate values for fully and partially recorded reflections; one set applies to both |
| `DAMP <dampfactor>` | damp shifts in the refinement [default 0.05] |
| `SIMILAR [<sd1> <sd2> <sd3>]` | restrain parameters to be the same for all runs, with SDs for SdFac, SdB, SdAdd [defaults 0.2, 3.0, 0.04] |
| `TIE <param> <target> <SDtarget>` | restrain `SdFac`, `SdB` or `SdAdd` to a target, weight \(1/\mathrm{SD}^2\). The default restrains `SdB` only, to 0 with SD 20. `NOTIE` removes all restraints; `TIE` without values sets the defaults. `TIE` and `SIMILAR` are mutually exclusive. |
| `SAMPLESD` | for very high multiplicity data (XFEL serial data). The final SDs are estimated from the weighted population variance, assuming the input σ² are proportional to the true errors. Switches refinement off unless explicitly requested. |
| `SDLAMBDA [<scale>]` | **lawless.** Fitted wavelength factor \((\lambda/\lambda_\mathrm{ref})^{\mathrm{SdLam}}\). See [Error model](../guide/error-model.md#wavelength-term-sdlambda). |

Example:

```
SDCORRECTION FULL 1.4 0.11 PARTIAL 1.4 0.05
```

## USESDPARAMETER

```
USESDPARAMETER [NO | DIAGONAL | COVARIANCE]
```

For the final \(\sigma(I)\), include the estimated error in the refined scale
parameters, from the inverse normal matrix. The default is `DIAGONAL` if the
keyword is omitted or given alone; `NO` switches it off. `DIAGONAL` uses the
parameter variances only; `COVARIANCE` uses the full matrix, which is slower but
may be more accurate.

The variance–covariance matrix is
\([V] = \frac{\sum w\Delta^2}{m - n}[H]^{-1}\), where \([H]\) is the normal
matrix, \(\sum w\Delta^2\) the minimised residual, \(m\) the number of
observations and \(n\) the number of parameters. For the scaled intensity
\(I' = I/g\),

\[
\mathrm{Var}(I') = \frac{1}{g^2}\left[\mathrm{Var}(I) + I'^2\,\mathrm{Var}(g)\right],
\qquad
\mathrm{Var}(g) = \left[\frac{\partial g}{\partial p}\right]^{\mathsf T}[V]\left[\frac{\partial g}{\partial p}\right]
\]

or, with `DIAGONAL`, \(\mathrm{Var}(g) = \sum_i (\partial g/\partial p_i)^2 V_{ii}\).

## PARTIALS

```
PARTIALS [[NO]CHECK] [TEST [<lower> <upper>]] [CORRECT <minimum_fraction>] [[NO]GAP [<maxgap>]]
```

Criteria for accepting complete or incomplete partials. Default
`CHECK TEST 0.95 1.05 CORRECT 0.95 NOGAP`. See
[Partially recorded reflections](../reference/partials.md).

## INITIAL

```
INITIAL UNITY | MEAN | MINIMUM_OVERLAP <minimum_overlap> | MAXIMUM_GAP <maximum_gap>
```

Initial scale factors from mean intensities (`MEAN`, default) or all 1
(`UNITY`).

If the fractional overlap between rotation ranges is below `minimum_overlap`
in too many ranges, scaling is switched off (as `ONLYMERGE`), and so is SD
refinement. Default 0.05; ≤ 0 skips the check. `maximum_gap` is the largest
number of contiguous rotation ranges allowed below the criterion [default 2].
The fractional overlap is the number of observations with a matching
observation in a different rotation range, over the total.

## INTENSITIES

```
INTENSITIES [SUMMATION | PROFILE | COMBINE [<Imid>] [POWER <Ipower>]]
```

Which intensity to use, when both summation-integrated (`I`) and
profile-fitted (`IPR`) are present, for all stages of the program. Profile
fitting is generally better, but for the strongest reflections summation is
often better. The default, `COMBINE`, uses a weighted mean depending on the raw
intensity (before LP correction):

\[
I = w\,I_\mathrm{pr} + (1 - w)\,I_\mathrm{sum},
\qquad
w = \frac{1}{1 + (I_\mathrm{raw}/I_\mathrm{mid})^{I_\mathrm{power}}}
\]

If `Imid` is not given, it is optimised automatically for the best overall
R-meas. `Ipower` defaults to 3.

## REJECT

```
REJECT [SCALE | MERGE] [COMBINE | SEPARATE] <sdrej> [<sdrej2>]
       [ALL <sdrej+-> [<sdrej2+->]]
       [KEEP | REJECT | LARGER | SMALLER]
       [EMAX <Emax>]
       [BATCH <batchrejectfactor>]
       [NONE]
```

Rejection criteria for outliers. Different criteria may be set for the scaling
and merging passes; if neither `SCALE` nor `MERGE` is given, the same values
are used for both. The default is `REJECT 6 ALL -8`: test within the I+ or I−
sets at 6σ, and between I+ and I− with a threshold adjusted upwards from 8σ
according to the strength of the anomalous signal (that adjustment is not
necessarily reliable).

With `ANOMALOUS ON`, the main outlier test in the merging step is done only
within the I+ and I− sets of each reflection: Bijvoet-related reflections are
treated as independent. `ALL` enables an additional test across all
observations; rejections from it are flagged `@` in the ROGUES file.

| sub-keyword | meaning |
|---|---|
| `SCALE` | values for the scaling pass |
| `MERGE` | values for the merging (final) pass |
| `COMBINE` | deviations computed over all datasets [default] |
| `SEPARATE` | deviations computed only between observations from the same dataset (e.g. MAD data) |
| `<sdrej>` | maximum deviation from the weighted mean, in σ [default 6] |
| `<sdrej2>` | special value for reflections measured twice [default `sdrej`] |
| `ALL <sdrej+->` | also test between I+ and I− in merging (only with `ANOMALOUS ON`). A negative value [default −8] means adjust upwards from the slope of the anomalous normal probability plot. |
| `<sdrej2+->` | the same for reflections measured twice |
| `KEEP` | in merging, if two observations disagree, keep both [default] |
| `REJECT` | … reject both |
| `LARGER` | … reject the larger |
| `SMALLER` | … reject the smaller |
| `EMAX <Emax>` | maximum normalised amplitude \(E\) [default 10 for acentrics]. Observations are rejected only if \(E > E_\mathrm{max}\) and \(I/\sigma > \mathrm{sdrej}\), allowing for poor normalisation in weak high-resolution bins. ≤ 0 switches it off. |
| `BATCH <batchrejectfactor>` | for batch scaling (e.g. XFEL data): after the initial scales, reject very weak batches with scale factor < `batchrejectfactor` × median scale |
| `NONE` | no outlier checking |

The test is described in [Outlier rejection](../reference/outliers.md). Under
`PROBE NEUTRON` the rejections are also tabulated against 2θ.

## ICERING

```
ICERING [R1 | R2 | NONE] [[NO]REJECT]
```

By default (`NOREJECT`), reflections in ice rings are left out of scaling and
normalisation, but included in the final statistics and the output file.
`REJECT` also leaves them out of those. `R1` is a list of 10 rings from Mosflm
(Harry Powell); `R2` (the default) is a list of 61 narrower rings from Clemens
Vonrhein, as used in autoPROC. `NONE` switches off ice-ring handling.

## ANOMALOUS

```
ANOMALOUS [OFF | ON]
```

| | |
|---|---|
| `OFF` | I+ and I− averaged together in merging [default] |
| `ON` | separate I+ and I− in the final pass, for statistics and merging. `ANOMALOUS` alone also means `ON`. |

Under `PROBE NEUTRON` it is off and the automatic switch-on is disabled; an
explicit `ANOMALOUS ON` still works.

## RESOLUTION

```
RESOLUTION [RUN <run>] [[LOW] <Resmin>] [[HIGH] <Resmax>]
```

Resolution limits in Å, in either order. `LOW` or `HIGH` followed by a number
sets one limit explicitly; an unset limit is taken from HKLIN. With `RUN`, the
limit applies to that run only, overriding a general limit; this works with
automatic run assignment. [Default: all data]

## ANALYSIS

```
ANALYSIS [CONE <angle>] [CCMINIMUM <cc>] [CCANOMMINIMUM <cc>]
         [ISIGMINIMUM <isig>] [BATCHISIGMINIMUM <isig>] [GROUPBATCH <range>]
```

| sub-keyword | meaning | default |
|---|---|---|
| `CONE` | half-angle (°) of cones about each reciprocal axis, for anisotropy analysis | 20 |
| `CCMINIMUM` | minimum half-dataset CC½, for resolution estimates | 0.3 |
| `ISIGMINIMUM` | minimum \(\langle\langle I\rangle/\sigma(\langle I\rangle)\rangle\), for resolution estimates | 1.5 |
| `BATCHISIGMINIMUM` | minimum \(\langle I/\sigma\rangle\) before averaging, for resolution by batch | 1.0 |
| `CCANOMMINIMUM` | minimum half-dataset CC½(anom), for the anomalous resolution limit | 0.15 |
| `GROUPBATCH` | group size in degrees for the analyses against batch | 1.0 |

The resolution estimates are printed in the results summary, overall and along
each reciprocal axis, as a guide to cut-offs. Those from CC½ and CC½(anom) come
from fitting \(\tfrac12(1 - \tanh z)\), \(z = (s - d_0)/r\), \(s = 1/d^2\),
where \(d_0\) is where the function is 0.5 and \(r\) the steepness. For very
negative CCs an offset parameter is added. (Curve fitting suggested by Ed
Pozharski.)

## ONLYMERGE

```
ONLYMERGE
```

Only do the merge step: no initial analysis, no scaling. SD correction and
outlier rejection are switched off unless given explicitly, equivalent to

```
SDCORRECTION NOREFINE 1.0 0.0 0.0
REJECT NONE
```

This is the basis of the fair comparison in
[Comparing runs](../guide/comparing-runs.md).

## DUMP and RESTORE

```
DUMP [<scale_file>]
RESTORE [<scale_file>]
```

`DUMP` writes all scale factors to a file after the main scaling, for
restarting with `RESTORE` or rerunning the merge step. Without a filename, the
file `SCALES` is used (or the file named by the environment variable `SCALES`;
not by a command-line argument). `RESTORE`
reads scales and SD-correction parameters from such a file.

## REFINE

```
REFINE [CYCLES <Ncycle>] [BFGS | FH | REFERENCE]
       [SELECT <IovSDmin> <E2min> [<E2max>]]
       [PARALLEL [AUTO | <Nprocessors> | <Fprocessors>]]
```

| sub-keyword | meaning |
|---|---|
| `CYCLES <Ncycle>` | number of refinement cycles. With `LAMBDAONLY` and Chebyshev normalisation, also the number of wavelength cycles. |
| `BFGS` | BFGS optimisation (the usual method) |
| `FH` | Fox–Holmes least squares (not recommended) |
| `REFERENCE` | scale against an external reference dataset given by `HKLREF`: see below |
| `SELECT <IovSDmin> <E2min> [<E2max>]` | selection limits for the two rounds of scaling: \(I/\sigma'\) limit for the first round (< 0 for automatic), and the \(E^2\) range for main scaling [defaults 0.8, 5.0]. Chosen automatically if unset. |
| `PARALLEL` | use several threads for scale refinement: `AUTO` (default with no argument; 1 thread per 200 000 observations, up to the maximum), a number of threads, or a fraction (< 1) of `OMP_NUM_THREADS` |

`PARALLEL` needs a build with OpenMP; see
[Installation](../getting-started/installation.md#multiple-threads). Results
agree with a single-threaded run to rounding, not bit for bit.

For `REFERENCE`, HKLREF should contain merged intensities (`IMEAN` or
`I+`/`I−`), or amplitudes, which are squared. Intensities are strongly
preferred: squared amplitudes from French–Wilson ("truncate") are biased.
`LABREF` picks the column, otherwise the first intensity (or amplitude) is used.
If I+ and I− are given, their unweighted mean is used. σ, if present, is taken
from the next column.

## EXCLUDE BATCH

```
EXCLUDE BATCH <b1> <b2> <b3> ... | <b1> TO <b2>
```

Batches to exclude altogether, as a list or a range. `BATCH` is a separate
word: `EXCLUDEBATCH` is rejected as an unrecognised keyword. One range per
line; repeat the keyword for more.

## TIE

```
TIE [SURFACE <sd>] [BFACTOR <sd>] [ZEROB <sd>] [ROTATION <sd>]
    [TILE <sd1> ... <sd5>] [TARGETTILE <r0> <w0>]
```

Apply or remove restraints. A negative SD means no tie.

| sub-keyword | restrains |
|---|---|
| `SURFACE` | spherical-harmonic parameters (`SECONDARY`, `ABSORPTION`) towards a sphere [default 0.001] |
| `BFACTOR` | neighbouring B-factors along rotation |
| `ZEROB` | all B-factors towards zero |
| `ROTATION` | neighbouring scales along rotation (mainly useful with `BATCH`) |
| `TILE` | CCD tile parameters: 5 SDs for radius, width, amplitude, centre, and Fourier coefficients |
| `TARGETTILE` | target values of tile radius and width |

Use these if scales vary too wildly. A `SURFACE` tie is always recommended
with `SECONDARY` or `ABSORPTION`.

## LINK and UNLINK

```
LINK   [SURFACE] ALL | <run_2> TO <run_1>
UNLINK [SURFACE] ALL | <run_2> TO <run_1>
```

`LINK` makes `run_2` use the same surface (`SECONDARY` or `ABSORPTION`)
parameters as `run_1`. This can stabilise the parameters when runs come from
the same crystal. By default, runs from the same crystal at similar
wavelengths are linked; `UNLINK` them if they differ. `ALL` is assumed if
omitted.

## BINS

```
BINS [RESOLUTION] <Nsbins> INTENSITY <Nibins>
```

Number of resolution and intensity bins for the analyses [default 10].

## CELL

```
CELL <a> <b> <c> <alpha> <beta> <gamma>
```

Override all cell dimensions read from the input files.

## BFACTOR FIRST

```
BFACTOR FIRST [RUN <run>]
```

After each refinement cycle, the relative B-factors are normalised so that the
largest is 0. This command instead makes the first rotation range (of the first
run, or of the run given) the zero. Not generally recommended.
