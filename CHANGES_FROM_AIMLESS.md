# Changes from upstream aimless

Comparison of local `main` (`eb8ec3a`, lawless 0.1.2) against `origin/main`
(`4bdbcfc`, CCP4 aimless 0.8.3, `https://ccp4forge.rc-harwell.ac.uk/ccp4/aimless.git`).
`origin/main` is the merge base: local `main` is 63 commits ahead and 0 behind.

```
54 files changed, 6958 insertions(+), 143 deletions(-)
  code (*.cpp, *.hh, CMake):  46 files, ~4100 lines
  docs, tools, .gitignore:     8 files + tools/*.py
```

Line numbers refer to the files on local `main` at `eb8ec3a`. Regenerate with
`git diff origin/main...main`.

---

## 1. Summary of features

| Feature | Keyword(s) | Main files |
|---|---|---|
| Per-reflection wavelength read, carried and written out | (column `LAMBDA`/`LAM`/`WAVELENGTH`) | `mtz_unmerge_io.cpp`, `hkl_unmerge.*`, `columnlabels.*`, `openinputfile.cpp`, `writeunmerged.cpp` |
| Chebyshev wavelength normalisation (refined in BFGS) | `LAUE NORMCHEBYSHEV`, `NORMLAMREF` | `scaletypes.*`, `scalemodel.*`, `aimless.cpp` |
| Gaussian-process wavelength normalisation (fixed pre-pass) | `LAUE NORMGPR*` | `scaletypes.*`, `scalemodel.*`, `aimless.cpp` |
| Per-run GP residual curve | `LAUE NORMGPRPERRUN` | `scalemodel.*`, `aimless.cpp` |
| Expected-sigma GP sample weights | `LAUE NORMGPRWEIGHT EXPECTED\|MEASURED` | `aimless.cpp` |
| Wavelength-only mode | `LAMBDAONLY` | `globalcontrols_aimless.hh`, `keywords_aimless.*`, `aimless.cpp` |
| Wavelength term in SD correction | `SDCORRECTION SDLAMBDA [<scale>]` | `sdctypes.*`, `sdmodel.*`, `keywords_aimless.*`, `aimless.cpp` |
| Lorentz correction on input | `LORENTZ [<p>]` | `hkl_controls.*`, `mtz_unmerge_io.cpp`, `keywords_aimless.*` |
| Radiation type / instrument | `PROBE NEUTRON\|XRAY [TOF\|QUASILAUE]` | `probe.*` (new), `keywords_aimless.*`, `aimless.cpp`, `printing.cpp`, `radiationdamageanalysis.cpp`, `anomdistribution.cpp`, `reject.*` |
| Per-observation λ in secondary-beam geometry | — | `hkl_datatypes.*`, `hkl_unmerge.*` |
| gnuplot (`.plt`) copies of NORMPLOT/ANOMPLOT/CORRELPLOT/ROGUEPLOT, and `LAMBDANORM.plt` | `PLOT [NO]GNUPLOT` | `plotfiles.*`, `controls.hh`, `analyseanom.cpp`, `analysesd.cpp`, `halfdataset.*`, `statistics.cpp`, `reject.*` |
| Rename to lawless; portable CMake build | — | `CMakeLists.txt`, `CMakePresets.json`, `version.hh`, `printing.cpp`, `aimless.cpp` |

---

## 2. New files

| File | Content |
|---|---|
| `probe.hh` | `class Probe` (`:25`) — static radiation/instrument state. Enums `Radiation {XRAY, NEUTRON}` (`:28`), `Instrument {TOF, QUASILAUE}` (`:31`). Inline `IsNeutron()` `:38`, `IsXray()` `:39`, `IsQuasiLaue()` `:41`, `Given()` `:43`; declarations `Set()` `:36`, `Name()` `:45` |
| `probe.cpp` | Static member definitions; `Probe::Set` `:10`, `Probe::Name` `:17` |
| `CMakePresets.json` | `default` (Debug) and `release` configure/build presets |
| `tools/twotheta_probe.py`, `separability.py`, `null_test.py`, `twotheta_sim2.py`, `tools/README.md` | Leave-one-out 2θ/λ bias diagnostics (Python, not part of the build) |
| `CHANGELOG.md`, `CLAUDE.md`, `README.md`, `lawless.md`, `lawless.html`, `lawless_aimless.html` | Documentation |
| `.gitignore` | Build and documentation intermediates |

---

## 3. Added functions and classes, by file

### `aimless.cpp`

| Line | Function / class | Purpose |
|---|---|---|
| 86 | `class GPRVarianceModel` | Variance model `σ² = a + b(λ)·I` for expected-sigma GP weights |
| 91 | `GPRVarianceModel::Fit(hkl_list, IovSDmin, output)` | Fits `b(λ)` in 8 equal-count λ bins from medians of σ² in 10 intensity quantiles; logs table |
| 155 | `GPRVarianceModel::B(lambda)` | Piecewise-constant `b` at λ |
| 165 | `GPRVarianceModel::Variance(lambda, I, var, Ipred)` | `max(σ²−bI,0) + b·max(I_pred,0)`, floored at `0.01σ²` |
| 185 | `GPRExpectedSamples(I, var, lam, ws, corrected, vmodel, index, rho, u)` | Leave-one-out GP samples for one reflection, mates reweighted by expected variance |

### `keywords_aimless.hh` / `keywords_aimless.cpp`

| Line | Function / class | Purpose |
|---|---|---|
| hh 45 | `class LORENTZ` | Keyword `LORENTZ [<p>]`; accessors `getLORENTZ()` `:59`, `getLorentzPower()` `:60` |
| cpp 59 | `LORENTZ::LORENTZ()` | Registers key `LORE` |
| cpp 68 | `LORENTZ::parse()` | Bare keyword → p = 0; one number → p; anything else is a syntax error |
| hh 67 | `class PROBE` | Keyword `PROBE`; accessors `getProbe()` `:80`, `getInstrument()` `:81`, `ProbeGiven()` `:83` |
| cpp 89 | `PROBE::PROBE()` | Registers key `PROB`, defaults XRAY/TOF |
| cpp 99 | `PROBE::parse()` | Parses `NEUTRON`/`XRAY`/`TOF`/`QUASILAUE` (compares tokens directly, since `TOF` < 4 chars) |
| hh 116, cpp 346 | `SCALES::setDefaultBatchMode()` | Switches any SCALES spec that did not choose a mode explicitly to batch mode; returns true if anything changed |
| hh 431 | `class LAMBDAONLY` | Keyword `LAMBDAONLY`; accessor `Lambdaonly()` `:440` |
| cpp 1208 | `LAMBDAONLY::LAMBDAONLY()` | Registers key `LAMBDAONLY` |
| cpp 1217 | `LAMBDAONLY::parse()` | Sets the flag |
| hh 510, 512 | `SDCORRECTION::SDC_Lambda()`, `SDC_LambdaScale()` | Accessors for `SDLAMBDA` and its optional scale (members at `:546`–`:548`) |
| hh 942 | `PLOT::GNUPLOToutput()` | Accessor for `PLOT [NO]GNUPLOT` |
| hh 1014 | `class LAUE` | Keyword `LAUE`; accessors `IsLaue()` `:1032`, `getWavelengthRanges()` `:1033`, `getLambdaRef()` `:1035`, `getGPRControl()` `:1036`, `HasGPR()` `:1037`, `HasGPRPerRun()` `:1038` |
| cpp 2364 | `LAUE::LAUE()` | Registers key `LAUE` |
| cpp 2372 | `LAUE::parse()` | `NORMCHEBYSHEV`, `NORMLAMREF`, `NORMGPR`, `NORMGPRLENGTH`, `NORMGPRBINS`, `NORMGPRMATERN`, `NORMGPRPERRUN`, `NORMGPRWEIGHT`; disambiguates on char 5 then full token; NORMCHEBYSHEV and NORMGPR mutually exclusive (fatal) |

### `scaletypes.hh` / `scaletypes.cpp`

`WavelengthChebyshevScale` (hh `:509`, struct `WavelengthRange` `:519`):

| Line | Function | Purpose |
|---|---|---|
| hh 525 | default constructor | Inactive (0 coefficients) |
| cpp 1340 | `WavelengthChebyshevScale(Ranges, LambdaRef)` | Assigns coefficient offsets per range, zero coefficients (ws = 1) |
| hh 532–560 | `Number()`, `Nranges()`, `LambdaRef()`, `Coefficients()` (`:542`), `IsActive()`, `Range()`, `IsConstantTerm()` | Inline accessors |
| cpp 1358 | `StoreCoefficients(Coeffs)` | Store log-coefficients and cache `h(λ_ref)` |
| cpp 1373 | `chebeval(c, z)` | Clenshaw evaluation |
| cpp 1389 | `chebbasis(degree, z, T)` | `T_k(z)` basis values |
| cpp 1401 | `rangeIndex(lambda)` | Range containing λ, −1 if none |
| cpp 1412 | `mapToZ(lambda, irange)` | λ → z ∈ [−1, 1] |
| cpp 1419 | `evalRange(lambda, irange)` | `h(λ)` with one range's polynomial (also used for extrapolation in plots) |
| cpp 1429 | `Scale(lambda)` | `ws = exp(h(λ) − h(λ_ref))`, 1 outside all ranges |
| cpp 1440 | `ScaleDeriv(lambda, dgdp)` | ws and `dws/da_k = ws·(T_k(z) − T_k(z_ref))` |
| cpp 1478 | `PrintNormalization(npoints)` | Log table of coefficients and w(λ) |
| cpp 1509 | `AsciiPlot(irange, width, height)` | ASCII plot of w(λ), `:` column at λ_ref |
| cpp 1579 | `asXML()` | `<WavelengthNormalisation>` block |
| cpp 1613 | `GnuplotScript(title, version)` | `LAMBDANORM.plt`: solid in range, dashed extrapolation |
| cpp 1762 | `FormatSave()` | Checkpoint dump |
| cpp 1783 | `Restore(FR)` | Checkpoint restore |

`WavelengthGPRScale` (hh `:612`, enum `KernelType` `:642`, struct `GPRControl` `:645`):

| Line | Function | Purpose |
|---|---|---|
| hh 652 / 657 | `GPRControl()`, `WavelengthGPRScale()` | Defaults: 50 bins, SQEXP, expected-sigma weights on |
| hh 673, 675 | `IsActive()`, `LambdaRef()` | Inline accessors |
| cpp 1812 | `kernelValue(xa, xb)` | Squared-exponential or Matérn-3/2 kernel in `x = log λ` |
| cpp 1829, 1834 | `struct GPRSample`, `GPRSampleByLambda()` | Sample record and sort predicate (file-local) |
| cpp 1838 | `Fit(lambdas, ratios, weights, ctrl, LambdaRef, fitlog)` | Equal-count/width-capped binning, ratio estimator with sandwich variance, marginal-likelihood grid over ℓ, σ_f, noise inflation; Eigen LLT; posterior mean + SD lookup table. Returns number of training bins |
| cpp 2198 | `Scale(lambda)` | `exp(g(λ) − g(λ_ref))`, 1 if inactive/out of range |
| cpp 2212 | `Uncertainty(lambda)` | Interpolated posterior SD (relative uncertainty of ws) |
| cpp 2225 | `PrintNormalization(npoints)` | Log summary, table and plot |
| cpp 2253 | `AsciiPlot(width, height)` | ASCII plot of w(λ) |
| cpp 2321 | `asXML()` | `<WavelengthNormalisationGPR>` block |
| cpp 2353 | `GnuplotScript(title, version)` | `LAMBDANORM.plt` with 1σ band and training bins |
| cpp 2437 | `FormatSave()` | Checkpoint dump |
| cpp 2459 | `Restore(FR)` | Checkpoint restore |

### `scalemodel.hh` / `scalemodel.cpp`

| Line | Function | Purpose |
|---|---|---|
| hh 67 | enum `ScaleParameterType` | Adds `WAVELENGTH` |
| hh 195 | `HasWavelengthScale()` | Chebyshev active |
| hh 199 | `SetWavelengthOnlyMode(flag)` | Zero non-wavelength derivatives |
| hh 202, cpp 2045 | `PrintWavelengthNormalization(output)` | Forwards to Chebyshev log table |
| hh 205, cpp 2051 | `WavelengthNormalizationXML()` | Forwards to Chebyshev XML |
| hh 209, cpp 2057 | `WavelengthGnuplot(title, version)` | Forwards to Chebyshev gnuplot script |
| hh 213 | `HasGPRWavelengthScale()` | GP requested |
| hh 215 | `HasPerRunGPRWavelength()` | `NORMGPRPERRUN` given |
| hh 217 | `NumberGPRRuns()` | Size of per-run curve vector |
| hh 219 | `GPRRunActive(irun)` | Per-run residual fitted for this run |
| hh 223 | `GPRExpectedSigma()` | `NORMGPRWEIGHT EXPECTED` |
| hh 225 | `GPRWavelengthActive()` | Global GP fit succeeded |
| hh 231, cpp 2064 | `FitGPRWavelength(lambdas, ratios, weights, output)` | Global GP fit driver |
| hh 238 | `GPRWavelengthScaleAt(lambda)` | Global GP ws(λ) |
| hh 241 | `GPRWavelengthScaleAt(irun, lambda)` | Global × per-run ws(λ) |
| hh 246, cpp 2082 | `FitGPRWavelengthRun(irun, lambdas, ratios, weights, output)` | Per-run residual fit driver |
| hh 252, cpp 2106 | `PrintGPRPerRunNormalization(output)` | Per-run residual tables |
| hh 254, cpp 2123 | `PrintGPRWavelengthNormalization(output)` | Global GP log output |
| hh 257, cpp 2129 | `GPRWavelengthNormalizationXML()` | Global GP XML |
| hh 261, cpp 2135 | `GPRWavelengthGnuplot(title, version)` | Global GP gnuplot script |

New members (hh `:497`–`:512`): `wavelength_scale`, `nwavscale`, `idxwavscale`,
`wavelength_only_mode_`, `gpr_scale`, `gpr_run_scales`, `gpr_perrun`,
`gpr_control`, `gpr_requested`, `gpr_lambda_ref`.

### `sdctypes.hh` / `sdctypes.cpp`

| Line | Function | Purpose |
|---|---|---|
| hh 50 | `SetLambdaPower(SDlam, LambdaRef)` | Set wavelength exponent and reference |
| hh 52, 53 | `SDlam()`, `LambdaRef()` | Accessors |
| hh 55, cpp 67 | `LambdaFactor(lambda)` | `(λ/λ_ref)^SdLam`, 1 if unused |
| hh 72, cpp 74 | `formatLambda()` | Log string, empty if unused |

New members `sdlam`, `lamref` (hh `:137`–`:138`).

### `sdmodel.hh` / `sdmodel.cpp`

| Line | Function | Purpose |
|---|---|---|
| hh 151, cpp 566 | `SDmodel::FitLambdaSDcorrection(hkl_list, LambdaRef, nbins, output, scale)` | Per-run exponent from leave-one-out χ² binned by (resolution × λ), using scaled intensities; slope of log χ² vs log(λ/λ_ref) is `2·SdLam` |

### `reject.hh` / `reject.cpp`

| Line | Function | Purpose |
|---|---|---|
| hh 28 | `class RejectAngleStats` | Static counter of observations/rejections in 15° 2θ bins (0–120°) |
| cpp 196 | `RejectAngleStats::Active()` | True under `PROBE NEUTRON` |
| cpp 198 | `RejectAngleStats::Clear()` | Reset counts |
| cpp 204 | `RejectAngleStats::Add(twotheta, rejected)` | Count one observation |
| cpp 214 | `RejectAngleStats::format()` | Log table of rejection rate vs 2θ |

### `plotfiles.hh` / `plotfiles.cpp`

| Line | Function | Purpose |
|---|---|---|
| hh 175 | `class GNUPLOT` (struct `Series` `:221`) | gnuplot writer with the same shape as `XMGRACE`; buffers series, writes script at close |
| hh 185 | `GNUPLOT::IsPlot()` | File requested |
| hh 211 | `GNUPLOT::EndLine()` | No-op (for call symmetry with XMGRACE) |
| cpp 866 | `GnuQuote(str)` (anon. namespace) | gnuplot string quoting |
| cpp 877 | `GnuColour(lcolour)` (anon. namespace) | xmgr colour number → RGB |
| cpp 888 | `GNUPLOT::Header(...)` | Title, ranges, ticks, labels, legend/square flags |
| cpp 908 | `GNUPLOT::Line(legend, lcolour, Symbol, Join)` | Start a series |
| cpp 921 | `GNUPLOT::Point(fmt, x, y)` | Append a point |
| cpp 930 | `GNUPLOT::Circle(lcolour, legend, Radius, Npoints)` | Circle series (ROGUEPLOT rings) |
| cpp 946 | `GNUPLOT::ClosePlot(Diagonal)` | Write datablocks and `plot` command |
| hh 346 | `RoguePlot::IsPlot()` | Now true if either xmgr or gnuplot file wanted |

### `mtz_unmerge_io.cpp`

| Line | Function | Purpose |
|---|---|---|
| 1270 | `WavelengthColumnAliases[]` (anon. namespace) | `{"LAMBDA", "LAM", "WAVELENGTH"}` in preference order |
| 1273 | `ColLookupNoCase(mtz, label)` (anon. namespace) | Case-insensitive column lookup across all datasets |

### Other headers

| File:line | Function | Purpose |
|---|---|---|
| `globalcontrols_aimless.hh:32` | `FlowControl::SetOnlyLambda()` | Disables initial/rough/main scaling, sets `onlyLambda` |
| `globalcontrols_aimless.hh:53` | `FlowControl::OnlyLambda()` | Accessor |
| `hkl_controls.hh:62` | `file_select::Lorentz()` | Lorentz correction requested |
| `hkl_controls.hh:63` | `file_select::SetLorentz(on, power)` | Set it |
| `hkl_controls.hh:65` | `file_select::LorentzPower()` | Power of λ |
| `hkl_datatypes.hh:695` | `Batch::Ldtype()` | MTZ batch LDTYPE (3 = Laue) |
| `hkl_unmerge.hh:202` | `observation_part::lambda()` | Per-part wavelength |
| `hkl_unmerge.hh:298` | `observation::lambda()` | Per-observation wavelength (mean over parts) |
| `halfdataset.hh:77` | `HalfDataset::PlotCorrel(plotxmgr, plotgnu)` | Signature change (see §4) |

---

## 4. Modified existing functions, by file

### `aimless.cpp` — `main()` (`:230`)

| Line | Change |
|---|---|
| 38, 52 | `#include "probe.hh"`, `<fstream>` |
| 348 | `LAMBDAONLY` → `FC.SetOnlyLambda()` |
| 382 | `LORENTZ`: set `file_sel.SetLorentz()` and log the correction formula |
| 414 | `PROBE`: `Probe::Set()`; under NEUTRON, `ANOMALOUS OFF` default, polarization fraction 0, `SCALES BATCH` default via `setDefaultBatchMode()`; logs every changed default |
| 484 | `LAMBDAONLY`: no outlier rejection for scaling or merging |
| 498 | `plotcontrol.gnuplotoutput` from `PLOT` |
| 525 | After HKLIN read, under `LAUE`: fatal error if no wavelength column; warning for batches with LDTYPE ≠ 3 |
| 560 | Warning for `PROBE NEUTRON QUASILAUE` (no harmonic deconvolution) |
| 705 | `LAMBDAONLY`: SD correction refinement off unless `SDCORRECTION REFINE` |
| 1024 | Chebyshev wavelength pre-pass: 5 BFGS cycles (all `REFINE CYCLES` under `LAMBDAONLY`) with wavelength-only derivatives; log, XML, `LAMBDANORM.plt`; under `LAMBDAONLY`, apply ws-only scales |
| 1084 | GP pre-pass: optional `GPRVarianceModel` fit; 3 iterations of leave-one-out sampling and `FitGPRWavelength`; log, XML, `LAMBDANORM.plt`; `LAMBDAONLY` apply |
| 1179 | Per-run residual GP: 2 iterations, samples per run, `FitGPRWavelengthRun` |
| 1667, 1670 | `WriteRogues` gets `gnuplotoutput`; `RejectAngleStats::Clear()` before merge-stage rejection |
| 1687 | Print 2θ rejection table if active |
| 1701 | `SDCORRECTION SDLAMBDA`: `SD_model.FitLambdaSDcorrection(...)` after final rejection |
| 1926 | Closing XML tag `</AIMLESS>` → `</LAWLESS>` |

### `scalemodel.cpp`

| Line | Function | Change |
|---|---|---|
| 33 | `ScaleModel::ScaleModel(...)` | Initialise wavelength/GP members |
| 47 | `ScaleModel::init` | Read LAUE/GPR controls; if primary `setup()` fails but wavelength normalisation requested, fall back to `SetConstant()`; build `WavelengthChebyshevScale` and recount parameters |
| 757 | `ScaleParameterTypeString` | `"WAVELENGTH"` |
| 1313 | `CountParameters` | Append `nwavscale` coefficients at `idxwavscale` |
| 1386 | `GetParameters` | Append Chebyshev coefficients |
| 1436 | `GetParameterType()` (vector) | `WAVELENGTH` entries |
| 1456 | `GetParameterType(Ipar)` | `WAVELENGTH` range |
| 1509 | `SetParameters` | Store Chebyshev coefficients |
| 1662 | `IsRefinable` | True if `nwavscale > 0` |
| 1826 | `ScaleFactor` | `g = ps·bs·ss·ds·ws`, ws = Chebyshev × GP × per-run GP |
| 1906 | `ScaleFactorDeriv` | ws factor in every derivative block; Chebyshev derivative block; zero non-wavelength derivatives in wavelength-only mode |
| 2142 | `NormaliseParameters` | Return early if `nprimaryscale == 0` |
| 2300 | `GetLowerBound` | `WAVELENGTH` unbounded |
| 2356 | `GetLargeShift` | `WAVELENGTH` → 0.5 |

### `keywords_aimless.cpp`

| Line | Function | Change |
|---|---|---|
| 140 | `SCALES::parse` | Sets `spec.scalemodegiven` on BATCH/ROTATION/SPACING/BROTATION (lines 178–219) |
| 1264 | `SDCORRECTION::SDCORRECTION` | Initialise `sdlambda`, `sdlamscale`, `sdlamnext` |
| 1290 | `SDCORRECTION::parse` | `SDLAMBDA [<scale>]` (lines 1357, 1430) |
| 2230 | `PLOT::PLOT` | `gnuplotoutput = true` |
| 2240 | `PLOT::parse` | `NOGNUPLOT` / `GNUPLOT` |

`keywords_aimless.hh:15` includes `probe.hh`. `InputAll_aimless.hh:23,47-49`: `InputAll`
also inherits `LAMBDAONLY`, `LAUE`, `PROBE`, `LORENTZ`.

### `scaletypes.hh` / `scaletypes.cpp`

| Line | Function | Change |
|---|---|---|
| hh 472, 491 | `ScaleSpecification` | New member `scalemodegiven` |
| cpp 13–17 | — | Includes `<cmath>`, `<limits>`, `<algorithm>`, `<Eigen/Dense>` |
| cpp 2483 | `ScaleSpecification::SetConstant` | Sets `scalemodegiven = true` |

### `mtz_unmerge_io.cpp`

| Line | Function | Change |
|---|---|---|
| 311 | `MtzUnmrgFile::AddHklList` | Logs which column the wavelength came from (`:415`) |
| 812 | `MtzUnmrgFile::get_refs` | Reads λ (or batch `ALAMBD`), applies Lorentz `sin²θ/λ^p` to I, σI, Ipr, σIpr before the input-scale block (`:1006`), passes λ to `store_part` (`:1168`), reports observations dropped for unusable geometry (`:1198`) |
| 1292 | `MtzUnmrgFile::get_col_lookup` | Falls back to `ColLookupNoCase` over the aliases for `LAMBDA` (`:1311`) |

### `hkl_unmerge.cpp` / `hkl_unmerge.hh`

| Line | Function | Change |
|---|---|---|
| cpp 29 | `data_flags::data_flags` | `is_lambda = false` (flag declared hh `:47`) |
| cpp 227 | `observation_part::observation_part` | New `lambda_in` argument (hh `:163`, default 0) |
| cpp 284 | `observation::observation` | Initialise `lambda_` |
| cpp 403 | `observation::IsigIsummation` | λ from single part, or mean over partials |
| cpp 1276 | `hkl_unmerge_list::store_part` | New `lambda` argument (hh `:849`, default 0) |
| cpp 3309 | `hkl_unmerge_list::CalcSecondaryBeams` | Passes `this_obs.lambda()` |
| cpp 3345 | `hkl_unmerge_list::CalcSecondaryBeamPolar` | New `lambda` argument (hh `:803`, default −1) |
| cpp 3372 | `hkl_unmerge_list::CalcSecondaryBeam` | New `lambda` argument (hh `:816`, default −1), passed to `HtoSr0` |

### `hkl_datatypes.cpp` / `hkl_datatypes.hh`

| Line | Function | Change |
|---|---|---|
| cpp 1419, hh 742 | `Batch::HtoSr0(hkl, lambda = -1)` | Uses per-observation λ when > 0, else batch `alambd` |

### `sdctypes.cpp`

| Line | Function | Change |
|---|---|---|
| 24, 28 | both `SDcorrection` constructors | Initialise `sdlam`, `lamref` |
| 81 | `SDcorrection::Correct(observation&, Iav)` | Multiplies σ' by `LambdaFactor(obs.lambda())` (`:88`) |

### `reject.cpp` / `reject.hh`

| Line | Function | Change |
|---|---|---|
| cpp 239 | `RejectOutlier` | Under `PROBE NEUTRON`, counts observations and rejections vs 2θ (`:338`) |
| cpp 649, hh 70 | `WriteRogues::WriteRogues` | New `gnuplotoutput` argument; `ROGUEPLOT.plt` |

### `plotfiles.cpp` / `plotfiles.hh`

| Line | Function | Change |
|---|---|---|
| cpp 10 | — | `#include "version.hh"` |
| cpp 90, 100 | `NormalProbPlot` ctor, `init` | New `GnuFileName` argument; gnuplot header |
| cpp 151, 167, 178, 186 | `NormalProbPlot::NewLine`, `OutputPoint`, `EndLine`, `ClosePlot` | Mirror each call to `GNUPLOT` |
| cpp 267, hh 314 | `CorrelPlot::Plot(plotfile, gnufile = "")` | Writes `CORRELPLOT.plt` alongside |
| cpp 360, 453 | `RoguePlot::RoguePlot`, `RoguePlot::End` | New `GnuFileName` argument; rings, axes and points to gnuplot |

### Callers of the plot changes

| File:line | Function | Change |
|---|---|---|
| `analyseanom.cpp:13` | `AnalyseAnom::AnalyseAnom` | `ANOMPLOT.plt` (`:39`) |
| `analysesd.cpp:359` | `AnalyseNormalProbability` | `NORMPLOT.plt` (`:371`) |
| `halfdataset.cpp:286` | `HalfDataset::PlotCorrel` | New `plotgnu` argument → `CORRELPLOT.plt` |
| `statistics.cpp:422` | `Statistics` | Passes `gnuplotoutput` to `PlotCorrel` (`:1165`) |
| `controls.hh:494` | `PlotControl` | New member `gnuplotoutput` (default true) |

### PROBE NEUTRON wording

| File:line | Function | Change |
|---|---|---|
| `anomdistribution.cpp:568` | `AnomDistribution::formatStatus` | Under NEUTRON, "anomalous signal" warning reworded as a Friedel-mate scaling diagnostic (`:589`) |
| `printing.cpp:193` | `PrintScalesByBatch` | Relative-B description: not a radiation-damage correction for neutrons (`:258`) |
| `printing.cpp:321` | `PrintDeviationsByBatch` | "radiation damage" → "stability" wording (`:414`, `:462`, `:482`) |
| `radiationdamageanalysis.cpp:112` | `RadiationDamageAnalysis::plot` | Heading, table title and graph description become "stability" under NEUTRON |

### Wavelength column plumbing

| File:line | Function | Change |
|---|---|---|
| `openinputfile.cpp:12` | `setup_columns` | `LAMBDA` optional column (`:37`) |
| `columnlabels.hh:150` | `column_select` | New `col_lambda` |
| `columnlabels.cpp:197` | `column_select::column_select` | Look up `LAMBDA` (`:224`) |
| `columnlabels.cpp:270` | `column_select::DataFlags` | `is_lambda` (`:289`) |
| `writeunmerged.cpp:50` | `WriteUnmerged::writeUnmergedMTZ` | Adds `LAMBDA` column after `TIME` (`:206`) |
| `writeunmerged.cpp:413` | `WriteUnmerged::writeParts` | Writes `part.lambda()` (`:459`) |
| `writeunmerged.cpp:473` | `WriteUnmerged::writeObservations` | Writes `this_obs.lambda()` (`:543`) |

### Other

| File:line | Function | Change |
|---|---|---|
| `globalcontrols_aimless.hh:23` | `FlowControl` ctor | `onlyLambda(false)` |
| `globalcontrols_aimless.hh:49` | `FlowControl::OnlyMerge` | Excludes `onlyLambda` |
| `hkl_controls.cpp:38` | `file_select::init` | `lorentz = false`, `lorentzpower = 0` |
| `printing.cpp:46` | `PrintTitle` | New LAWLESS banner, lines centred by a lambda helper |
| `version.hh` | — | `PROGRAM_NAME` `LAWLESS`, version `0.1.2`, date 22 October 2026 |

---

## 5. Build system

`CMakeLists.txt`:

- `cmake_minimum_required` 2.8 → 3.16.
- `find_package(CCP4 ...)` replaced by `find_path`/`find_library` for clipper,
  ccp4c, mmdb2, boost, Eigen3, tnt, jama, cctbx and scitbx, guided by the cache
  variables `CCP4_DIR` (falls back to `$CCP4`, then the newest `/Applications/ccp4-*`),
  `CCP4_SRC` and `CCTBX_DIR` (falls back to `$CONDA_PREFIX`). Missing dependencies
  are listed in a single fatal error.
- `BOOST_TIMER_ENABLE_DEPRECATED` defined.
- Eigen3 include directory added (GP solver).
- `probe.cpp` added to `AIMLESS_SOURCES`.
- Target renamed `aimless` → `lawless`; POST_BUILD symlink `build/aimless → lawless`.
- macOS: POST_BUILD `install_name_tool` fix for CCP4 dylibs whose install names point
  at nonexistent paths; `CMAKE_INSTALL_RPATH_USE_LINK_PATH ON`.

`CMakePresets.json` (new): `default` (Debug) and `release` presets, build in `build/`.
