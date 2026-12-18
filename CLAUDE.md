# aimless — CCP4 Data Scaling Program

## Overview

`aimless` scales and merges X-ray (and now Laue) crystallographic reflection data from unmerged MTZ files. Written in C++ using CCP4/Clipper libraries.

**Build:**
```bash
cmake --preset default        # configure (uses CMakePresets.json)
make -C build -j4             # compile -> build/lawless
```

`default` (= `release`, and what a bare `cmake` gives) is an optimised `-O3`
build **with asserts kept** (CMakeLists strips `-DNDEBUG`; costs nothing
measurable). `debug` builds `-g` into `build-debug/`, ~12x slower. OpenMP: on
macOS Apple clang needs Homebrew `libomp` (keg-only); CMakeLists sets
`OpenMP_ROOT` to it and links `OpenMP::OpenMP_CXX` (`OpenMP_EXE_LINKER_FLAGS`
is empty for libomp, so linking by flags fails). Threads are still used only
with `REFINE PARALLEL [n]` (`nprocs` defaults to 1, `controls.cpp`). Measured on
a 116-batch Laue set: old Debug 190 s, `-O3` 15 s, `-O3` + 8 threads 8 s.
**Byte-identical regression checks only hold between builds of the same type
and thread count**: `-O3` (FMA contraction) and thread count move ~1 % of MTZ
values by up to ~1e-5 relative; statistics and rejection counts are unchanged.

The CMake target and binary are named `lawless` (it was `aimless` up to
and including 0.1.0); sources, keyword classes and the CMake project name keep `aimless`.
A POST_BUILD rule also makes `build/aimless` a symlink to `lawless`.

`CMakeLists.txt` finds every dependency with `find_path`/`find_library`,
guided by three cache variables that also read the environment: `CCP4_DIR`
(default `$CCP4`, then newest `/Applications/ccp4-*`), `CCP4_SRC` (clipper,
mmdb2, libccp4 headers: a source checkout or unpacked tarballs) and `CCTBX_DIR`
(default `$CONDA_PREFIX`). On Ubuntu everything is apt packages on system paths
and none is needed. On macOS everything except cctbx can come from Homebrew
(brewsci/bio for clipper, libccp4, mmdb2), with no CCP4 install: that build and
the CCP4 one give identical output. C++14 is required (Homebrew Eigen 5).
TNT/JAMA are not a dependency: MinLib's `TNT::Vector`/`Fortran_Matrix` are its
own copies in `vec.h`/`fmat.h`, and the eigen solve is scitbx. Here: `CCP4_SRC=~/ccp4-8.0-src/checkout`,
`CCTBX_DIR=~/miniforge3/envs/cctbx`; without `CCP4_SRC` the brewsci/bio headers
in `/opt/homebrew/include` are picked up instead (also verified identical). The
VSCode rebuild task deletes `CMakeCache.txt`, so these must be in the
environment, not only `-D`. On macOS a POST_BUILD rule rewrites any library
install name that points at a nonexistent path (CCP4's Jenkins paths) to the
library's real directory; `CMAKE_INSTALL_RPATH_USE_LINK_PATH` keeps
`@rpath/libcctbx.dylib` resolvable after `cmake --install`. Full user-facing
instructions are under "Building" in `README.md`.

In VSCode: `Cmd+Shift+B` runs the default build task.

---

## Scale model

Each reflection's scale factor is:

```
g = ps × bs × ss × ds × ws
```

| Factor | Symbol | Description |
|--------|--------|-------------|
| Primary scale | `ps` | Per-run/batch multiplicative scale |
| B-factor | `bs` | Isotropic B via `exp(-B·s²)` |
| Secondary beam | `ss` | Angular correction |
| Detector/tiling | `ds` | Detector gain correction |
| **Wavelength** | `ws` | Chebyshev *or* GP normalisation, optionally times a per-run residual (Laue only) |

`ws = 1.0` when Laue mode is inactive (monochromatic data; backward-compatible).

---

## Chebyshev wavelength normalisation

### Parameterisation — log space

Coefficients represent **h(λ) = log f(λ)** fitted as a Chebyshev polynomial:

```
z(λ) = (2λ − λmin − λmax) / (λmax − λmin)   [maps [λmin,λmax] → [−1,1]]
h(λ) = Σ_{k=0}^{N} a_k T_k(z)               [Clenshaw's algorithm on LOG scale]
ws(λ) = exp(h(λ) − h(λ_ref))                 [always positive by construction]
```

Using the log of the scale polynomial (rather than the scale directly) guarantees `ws > 0` for any coefficient values, preventing the BFGS from stepping into singular or negative-scale regions.

Derivative for least-squares refinement:

```
dws/da_k = ws · (T_k(z) − T_k(z_ref))
```

The `T_k(z)` term belongs to the observation's range and the `T_k(z_ref)` term
to the reference wavelength's range. When they differ, the reference range's
coefficients still get `−ws·T_k(z_ref)`, because `h(λ_ref)` normalises every
range. (Before 0.1.3 that term was dropped; a finite-difference check on a
two-range model now agrees to 1e-10.)

Initial coefficients `[0, 0, 0, ...]` give `ws = 1` everywhere (flat spectrum).

Up to 5 wavelength ranges supported, each with its own polynomial degree and coefficient set. Ranges must not overlap (the parser makes overlap, `lam_min >= lam_max` and a negative degree fatal; touching ends are allowed, and the first range wins at the shared point); reflections outside all ranges get `ws = 1.0`. `NORMLAMREF` outside every range gives a warning after HKLIN is read: `h_ref` is then 0 and the curve is not normalised to 1 anywhere.

### Class: `WavelengthChebyshevScale` (`scaletypes.hh/.cpp`)

```cpp
WavelengthChebyshevScale(
    const std::vector<WavelengthRange>& Ranges,
    const double& LambdaRef);

struct WavelengthRange {
    double lam_min, lam_max;
    int degree;
    int offset;  // index into flat coefficients vector (set by constructor)
};

double Scale(const double& lambda) const;          // returns ws = exp(h(λ) - h_ref)
double ScaleDeriv(const double& lambda,
                  std::vector<double>& dgdp) const; // fills gradient, returns ws
std::string PrintNormalization(int npoints=12) const; // log table for output file
```

`f_ref` in the private members stores `h(λ_ref)` (the log-polynomial value at the reference wavelength), not f(λ_ref) as the name might suggest.

### Integration in `ScaleModel` (`scalemodel.hh/.cpp`)

- Single global `WavelengthChebyshevScale wavelength_scale` per `ScaleModel`
- Parameters appended after detector block in the flat parameter vector (`idxwavscale`)
- `GetParameterType()` returns `ScaleModel::WAVELENGTH` for these indices
- `HasWavelengthScale()` — predicate used to trigger the Laue pre-pass
- `SetWavelengthOnlyMode(bool)` — when true, `ScaleFactorDeriv` zeros all non-WAVELENGTH derivatives so BFGS only moves Chebyshev coefficients
- `GetLargeShift()` returns 0.5 for WAVELENGTH parameters (limits BFGS step size)
- `IsRefinable()` includes `nwavscale > 0` so Laue-only mode is not treated as non-refinable

---

## Gaussian-process (GPR) wavelength normalisation

Non-parametric alternative to the Chebyshev model. Selected with `LAUE NORMGPR`.
**Mutually exclusive with `NORMCHEBYSHEV`** — the parser raises a fatal error if
both are given (in either order). Use one method or the other.

### Key difference from Chebyshev: it is NOT refined in BFGS

The GP is fitted **once** in a dedicated pre-pass directly from the data, then
applied as a **fixed multiplicative correction** (a precomputed lookup table).
It contributes **zero parameters** to the scale-model parameter vector and has
**zero derivatives** in `ScaleFactorDeriv`. So none of the parameter-management
machinery (`CountParameters`, `GetParameters/SetParameters`, `GetParameterType`,
`GetLargeShift`) is touched — much simpler than the Chebyshev integration.

### Algorithm (`WavelengthGPRScale::Fit`, `scaletypes.cpp`)

1. **Empirical response** (built in `aimless.cpp`, not via BFGS): for each
   reflection with ≥2 accepted observations passing the I/σ cut, form the
   **leave-one-out** ratio `ρ = I_obs / <I>_other-mates` at each observation's
   wavelength, with weight `u = <I>_other-mates / σ²`. Leave-one-out avoids the
   self-bias that a plain mean would introduce at low multiplicity. Weak and
   negative intensities are kept — the ratio estimator handles them, and
   cutting them biases the response at the spectrum edges.
   The whole sample-building step is **iterated 3×**: each pass divides the
   mates by the current `ws(λ)` before averaging, so the mates' mean is free of
   wavelength response. Without this the raw ratio measures the response only
   relative to the (wavelength-dependent) mixture of wavelengths at which the
   mates happen to have been measured. The iteration converges on the same
   consistency condition the Chebyshev refinement reaches by least squares
   (typically converged by pass 2).
2. **Bin** the sorted `(λ, ρ, u)` samples into **equal-count** bins, closing a
   bin at whichever comes first: the nominal population `N/nbins`, or a cap of
   `4·(log-λ span)/nbins` on the bin's width in `log λ`. Equal count alone
   gives every training point comparable precision (uniform-width bins do not —
   a Laue dataset has orders of magnitude more observations at the peak of the
   spectrum than in its tails); the width cap stops the sparse tail collapsing
   into one very wide bin whose centroid sits far from the end of the range.
   Each bin gives one training point by the linear-space **ratio estimator**
   `r = Σuρ/Σu` with the sandwich variance `Σu²(ρ−r)²/(Σu)²`; the target is
   `h = log r`, `var(h) = var(r)/r²`. A mean of per-observation *log*-ratios
   (the original estimator) is badly biased and heavy-tailed for weak data.
3. **Fit** a GP to `h_b` in log-intensity space with a squared-exponential
   (default) or Matérn-3/2 kernel, **a constant mean**, and the kernel
   evaluated in the **warped coordinate `x = log λ`**. Length scale `ℓ`,
   signal sdev `σ_f` and a **noise-inflation factor `α`** (multiplying the bin
   variances) are chosen *together* by maximising the **log marginal
   likelihood** over a grid. Solved via Eigen `LLT` (Cholesky) of
   `σ_f²K + diag(α·var) + jitter`.
4. **Lookup table**: evaluate the posterior mean `g(λ)` on a dense uniform grid,
   **held constant outside the outermost training points** so the fit can never
   run away where there is no data. The posterior SD is still evaluated at the
   true λ, so the widening band keeps showing that the extremes are unsupported.

`Scale(λ) = exp(g(λ) − g(λ_ref))` — log space guarantees `ws > 0`; reference
normalisation makes `ws(λ_ref) = 1`. Returns `1.0` outside `[λmin, λmax]` or if
the fit was skipped (too few samples/bins).

#### Why these choices (measured, not assumed)

The first implementation produced strongly oscillatory `w(λ)`. Diagnosis on
`test_data/ca_thio`: the marginal likelihood pinned `ℓ` at the **lower** end of
its search grid on nearly every trial, i.e. the GP was interpolating bin means.
Two causes, both fixed above:

- **Noise underestimated.** `SEM² = var/count` ignored that `1/σ²` weights make
  the *effective* sample size several times smaller than the count (Kish
  `n_eff = (Σw)²/Σw²` was as low as 5 for a 151-observation bin) — a noise
  variance too small by up to ~25×.
- **A single stationary kernel in λ cannot fit both ends.** The spectrum rises
  steeply over a narrow interval at short λ and is broad and flat at long λ;
  short `ℓ` was the only way to follow the rise, and it made everything else
  wiggle. `x = log λ` makes the response near-stationary.

Held-out cross-validation (fit on a random half of the observations, score
against bins from the other half) gives **χ²/n = 4.34 for the original fit vs
2.22 for the current one** — the oscillations did not reproduce on independent
data. Note that the original fit gives a slightly *lower* Rmerge (0.218 vs
0.226), which is what overfitting looks like: R-factors reward a curve that
absorbs random variation. On the same test the current GP matches the Chebyshev
model (Rmerge 0.226 vs 0.224, Rmeas 0.276 both, `<I/σ>` 14.6 vs 14.5) while
staying smooth and flat where the Chebyshev diverges at long λ.

### Sample weights: expected, not measured, sigma (`NORMGPRWEIGHT`)

The training ratio `r = Σuρ/Σu` with `u = M/σ²` has a flaw wherever σ² grows
with I (counting statistics): an observation that came out low by chance also
has a small measured σ, so `u ∝ 1/ρ` and `r` becomes a **harmonic mean**
dominated by the weakest observations. On the rubredoxin McStas simulations
this produced a fake cliff below 2.0 Å, bins jumping by ±30 %, the length scale
pinned near its lower limit, and R-merge 0.43–0.65.

The default (`LAUE NORMGPRWEIGHT EXPECTED`) takes the weight from the variance
the observation would have had at the model's predicted intensity:

```
sigma_exp^2 = max(sigma^2 - b*I, 0) + b*max(I_pred, 0),   I_pred = ws(λ)·M
```

so each observation keeps its own background term and only its counting term
is replaced. `b(λ)` is fitted in 8 equal-count wavelength bins from the medians
of σ² in 10 quantiles of I (`GPRVarianceModel` in `aimless.cpp`, logged as a
table); b = 0 (σ independent of I, e.g. ca_thio, chymotrypsin) gives back the
measured σ. The mates' mean `M` is itself re-weighted by `ws²/σ_exp²`
(`GPRExpectedSamples`). `NORMGPRWEIGHT MEASURED` restores the old weights
exactly.

**Validated on 9 datasets** (MaNDi Mantid and DIALS, LADI, ca_thio,
chymotrypsin, MPro, hCAII, two rubredoxin sims) by re-merging every mode's
unmerged output on the **common** surviving observation set through one
`ONLYMERGE` pass with no rejection and no SD correction — rejection counts
differ between modes, so the runs' own summary statistics are not comparable:

| dataset | CC½ measured → expected | Rpim measured → expected |
|---|---|---|
| real data (7 sets) | −0.007 to +0.015 (3 up, 2 down, 2 equal) | lower or equal on 6, +0.002 on ca_thio |
| rubr_old (sim) | 0.390 → 0.948 | 1.245 → 0.130 |
| rubr_new (sim) | 0.388 → 0.976 | 1.427 → 0.093 (Chebyshev 0.081) |

Two alternatives were tried and rejected. A non-parametric `V(I)` (median σ²
vs I, isotonic) applied as `σ²·V(Î)/V(I)` was neutral on real data but left
rubr_new at CC½ 0.69. The additive form `σ² − V(I) + V(Î)` was worse
everywhere: when `Î < I` it subtracts, hits the floor, and gives high outliers
huge weights.

On DIALS profile-fitted data (σ² ∝ I^1.2) the linear `b` takes the whole of
σ² (`b·I/σ²` = 1.00 in every bin), the bins become very precise and the noise
inflation lands at its upper grid limit (15.8), which now triggers a warning.
On the fair score that dataset is nonetheless the best of all modes
(CC½ 0.933 vs 0.921 measured), so the warning flags this, it is not a failure.

The fix is in the weights, not the estimator. The fair-scoring recipe is the
one under "Comparing runs".

### Integration in `ScaleModel`

- Members `WavelengthGPRScale gpr_scale`, `GPRControl gpr_control`,
  `bool gpr_requested`, `double gpr_lambda_ref`, and for the per-run option
  `std::vector<WavelengthGPRScale> gpr_run_scales`, `bool gpr_perrun`.
- `HasGPRWavelengthScale()` — triggers the GP pre-pass (parallel to
  `HasWavelengthScale()` for Chebyshev).
- `FitGPRWavelength(lambdas, logratios, weights, output)` — driver called from
  the pre-pass; forwards to `gpr_scale.Fit`.
- In `ScaleFactor`/`ScaleFactorDeriv`: `ws *= gpr_scale.Scale(obs.lambda())`,
  then `*= gpr_run_scales[jscale].Scale(obs.lambda())` when the per-run residual
  is active (`jscale` is the run index — see `GPRRunActive`).
  In the deriv path the fixed factor `wsgpr` also scales the Chebyshev
  derivative block (defensive: keeps the two correct if ever combined, though
  the parser forbids that — they are mutually exclusive keywords).
- `haveWavelength` in `init` is true when **either** Chebyshev ranges or GPR is
  requested, so the constant-primary fallback (LAMBDAONLY without
  `SCALES CONSTANT`) works for GPR too.

### Per-run residual normalisation (`LAUE NORMGPRPERRUN`)

A single global `w(λ)` is a compromise if the incident spectrum drifts between
runs. `NORMGPRPERRUN` fits each run an **additional residual** curve, so the
total correction is

```
ws(λ, run) = w_global(λ) × w_run(λ)
```

Fitting a residual rather than a full per-run spectrum is what keeps this well
conditioned: the global curve carries the (large) spectral shape using all the
data, and each run only has to explain its departure from it. A run with no
departure fits flat at 1.0 and changes nothing; a run with too few samples
degrades to the global curve rather than to noise.

The residual samples are the same leave-one-out ratios as the global fit, with
one change: **both the observation and its mates are first divided by the total
correction already in force** (`ScaleModel::GPRWavelengthScaleAt(irun, λ)`).
Samples are assigned to the run of the *observation*, while the mates may come
from any run — that is what makes the residual relative to the common
consensus rather than to the run itself. Two iterations (the global fit uses
three).

Because the GP contributes **no parameters** to the refinement vector, this
needed no parameter-management changes at all — only the vector of
`WavelengthGPRScale` indexed by run and the extra factor in the two scale
paths.

- `HasPerRunGPRWavelength()`, `GPRRunActive(irun)`, `NumberGPRRuns()`
- `FitGPRWavelengthRun(irun, lambdas, ratios, weights, output)` — per-run driver
- `PrintGPRPerRunNormalization(output)` — logs each run's residual table
- The per-run loop lives in `aimless.cpp`, after the global GP loop, and only
  runs if the global fit succeeded.

**Diagnosing a null result:** compare the per-run `sigma_f` in the log against
the global one. A per-run `sigma_f` two or more orders of magnitude smaller
means the GP is reporting that there is no per-run drift to correct — which is
a real answer, not a failed fit. Note also that this corrects *means*: a
per-run wavelength effect that is an increase in **scatter** rather than a
systematic shift will fit flat, and no wavelength normalisation of any kind can
absorb it (only the SD correction can).

### Log & XML output

`WavelengthGPRScale::PrintNormalization` (via
`ScaleModel::PrintGPRWavelengthNormalization`) writes to the log: the reference
wavelength, range, kernel, length scale (in `log λ` units **and** its Å
equivalent at `λ_ref`), `σ_f`, noise-inflation factor, training-bin count, a
`w(λ)` sample table, and an ASCII line plot of `w(λ)`
(`WavelengthGPRScale::AsciiPlot`, reference wavelength drawn as a `:` column).
Each of the 3 fit passes logs its own one-line summary, plus a warning if the
length scale lands on either end of its search grid (a sign the fit is
following noise, or is featureless).

`WavelengthGPRScale::asXML()` (via `ScaleModel::GPRWavelengthNormalizationXML()`,
emitted from `aimless.cpp` after the log table) writes a
`<WavelengthNormalisationGPR>` block to XMLOUT: `<ReferenceWavelength>`,
`<LambdaMin>`/`<LambdaMax>`, `<Kernel>`, `<LengthScale>`, `<SigmaF>`,
`<NoiseInflation>`, `<TrainingBins>`, and a `<Normalisation>` table of 21
`<point>` (`<lambda>`,`<w>`,`<uncertainty>`) samples. Mirrors the Chebyshev
`<WavelengthNormalisation>` block on the `lawless` branch.

### LAMBDANORM.plt gnuplot file + uncertainties

The GP fit also produces a **posterior SD** (`grid_sd`, computed in `Fit()` from
the Cholesky factor: `var = k(λ,λ) − v·v`, `v = L⁻¹k_*`).
`WavelengthGPRScale::Uncertainty(λ)` interpolates it; in log space this is the
relative (fractional) uncertainty of `ws(λ)`. It appears as `<uncertainty>` in
the XML and as column 3 of the LAMBDANORM.plt file.

`WavelengthGPRScale::GnuplotScript(title, version)` (via
`ScaleModel::GPRWavelengthGnuplot()`) returns a **self-contained gnuplot script**
written by `aimless.cpp` to a file named **`LAMBDANORM.plt`** (in the GP pre-pass).
It has a header comment (program/version from `version.hh`, run title, and the
`gnuplot -p LAMBDANORM.plt` open instruction), an inline `$LAMBDANORM` datablock
(columns: `λ  w  rel_uncertainty  w_lo  w_hi`), a `$LAMBDABINS` datablock with
the **binned observations the GP was fitted to** (`λ  w_bin  σ(w_bin)`), and a
`plot` of the `w(λ)` line over a 1σ `filledcurves` band with the bins as
error-bar points. The bins are the diagnostic that matters: the curve should
follow them without chasing individual points.
Gnuplot (≥5.0) is preferred over the deprecated
loggraph/xmgrace plot files (ROGUEPLOT/NORMPLOT/ANOMPLOT/CORRELPLOT).
**Convention:** gnuplot scripts carry the extension `.plt`; the extensionless
plot files are the inherited xmgrace/loggraph format.

Advantage over Chebyshev: adapts to variable data density via the
heteroscedastic noise model and avoids polynomial runaway at sparse wavelength
extremes (outside the range it returns a flat `ws = 1`, never a divergent tail).

Eigen3 lives at `${SRC}/eigen-3.4.0` and is added to `include_directories` in
`CMakeLists.txt`; the dependency is confined to `scaletypes.cpp`.

---

## gnuplot copies of the inherited plots

`NORMPLOT`, `ANOMPLOT`, `CORRELPLOT` and `ROGUEPLOT` are also written as
`NORMPLOT.plt` etc. All four go through one class, `XMGRACE` in
`plotfiles.cpp`; `GNUPLOT` beside it has the same `Header`/`Line`/`Point`/
`EndLine`/`ClosePlot` shape and is called next to every `XMGRACE` call in
`NormalProbPlot`, `CorrelPlot` and `RoguePlot`. It buffers points and writes
the whole script in `ClosePlot`, because gnuplot needs the datablocks before
the `plot` command. Colour numbers are the xmgr ones, mapped to RGB.

`PLOT NOGNUPLOT | GNUPLOT` (default on, `PlotControl::gnuplotoutput`) is
independent of `PLOT NOXMGR | XMGR` and also gates `LAMBDANORM.plt`. The xmgr
files and the log are byte-identical to the build without this (checked on
`test_data/gal`). One side effect: `RoguePlot::IsPlot()` is now true if
*either* file is wanted, so under `PLOT NOXMGR` the ROGUEPLOT XML block is now
filled in rather than empty (unless `NOGNUPLOT` too).

---

## Secondary-beam / absorption geometry for Laue

The secondary beam is `ŝ_out = ŝ_in + λ·q`, so the **wavelength sets the
scattering angle**. `Batch::HtoSr0` used to form the diffraction vector from
`batchinfo.alambd`, the batch wavelength — exact for monochromatic data, where
every observation in the batch shares it, and wrong for Laue. Over a 2.10–3.90 Å
band that misdirects the secondary beam by a **median 6.4°**, a quarter of
observations by more than 10°, worst case 18°. The azimuth about the beam is
unaffected; the whole error is in 2θ and is systematic in λ.

`HtoSr0`, `CalcSecondaryBeam` and `CalcSecondaryBeamPolar` now take an optional
wavelength, defaulting to `-1` meaning "use the batch wavelength", so every
existing call is unchanged. The single caller, `CalcSecondaryBeams`, already
holds the observation and passes `observation::lambda()` — which itself falls
back to the batch wavelength when the file has no LAMBDA column, so
monochromatic behaviour is preserved twice over.

Each of those three functions has exactly one call site; the values they produce
are consumed only by `obs.GetS2()` → the secondary/absorption scale in
`scalemodel.cpp`, and `obs.GetS()` → the axes of the ROGUES plot.

### What the batch header needs before any of this works

`Batch::init` rejects orientation data if `det(U) <= 0.9` or `U == I`, and
`ScaleModel` then refuses `SECONDARY`/`ABSORPTION` with "can't use Secondary
Scale unless we have valid orientation information". To supply it:

- `UMAT` is **column-major** (`MVutil::SetCMat33` reads `m[0],m[3],m[6]` as the
  first row), and must satisfy `U·B = UB` with `B` exactly as `Scell::Bmat`
  builds it from the **symmetry-constrained** cell — pointless constrains batch
  cells on output, so a `U` paired with an unconstrained cell will not survive.
- `SOURCE` is **anti-parallel to the beam**, `E1` is the principal rotation
  axis. `MakePermutationMatrix(SOURCE, E1)` builds the Cambridge frame from
  those two, putting z exactly on `E1` and x in the beam/`E1` plane, so the
  header frame need not be canonical — it only has to be self-consistent and
  to name the beam and the axis correctly.
- **A `ROT` column is mandatory.** `mtz_unmerge_io.cpp` has
  `if (col_sel.col_Rot < 0) {phi = batch;}` — with no ROT column aimless uses
  the *batch number* as φ and back-rotates the source vector by hundreds of
  degrees. For stills whose exposure-to-exposure rotation is carried in `U` and
  `SOURCE`, write `ROT = 0`. `ValidScaleModel::init` now enforces this
  (`validsecondary` starts from `colflags.is_Rot`).
- **A batch phi range is not needed.** Nothing in the secondary-beam geometry
  reads it, so a zero range (stills) no longer disables `SECONDARY`; it only
  disables rotation-smoothed primary scales. Checked on a MaNDi file: zero
  range and a fake 1° range give identical logs and `SCALES` apart from the
  φ labels.

---

## Wavelength term in the SD correction (`SDCORRECTION SDLAMBDA`)

`SDCORRECTION` fits `sigma' = SdFac*sqrt(sigma^2 + SdB*I + (SdAdd*I)^2)` — three
terms, all functions of **intensity**. Laue data can carry a variance component
that depends on **wavelength** instead, which none of them can represent.

It is a variance, not a bias, so no wavelength normalisation can absorb it
either: `LAUE NORMGPRPERRUN` correctly fits a flat residual against it, because
a scale model corrects means. Giving the intensity-only model its own copy per
run does not help either — `SDCORRECTION REFINE INDIVIDUAL` sends SdFac to
0.46–1.77 and SdAdd to 0.10–0.61 in opposition (they trade off directly, since
SdFac multiplies the SdAdd term) and trebles the pack-to-pack chi^2 spread. The
missing ingredient is the *shape*, not the granularity.

```
SDCORRECTION ... SDLAMBDA [<scale>]     ->   sigma' *= (lambda/lambda_ref)^SdLam
```

One exponent per run, from `SDmodel::FitLambdaSDcorrection`. chi^2 is a variance
ratio, so scaling sigma by F divides it by F^2; with `chi^2 ~ (lambda/lref)^m`
the exponent is `m/2`, and the constant part is left to SdFac. `lambda_ref` is
`LAUE NORMLAMREF`. The optional `<scale>` multiplies the fitted exponent and
defaults to 1 — it is a manual damping knob, not normally needed.

### Four things the fit has to get right

These were all found the hard way; three of them produce a *plausible-looking*
wrong answer rather than an obvious failure.

1. **Scaled intensities.** Use `obs.kI()` / `obs.ksigI()` throughout, including
   the leave-one-out mean. Mixing scaled and unscaled is wrong anywhere, but for
   Laue it is wrong in a specifically wavelength-correlated way, because the
   scale is itself a strong function of wavelength — it manufactures exactly
   the trend the term then "corrects".
2. **Fit within resolution bins.** lambda and resolution are correlated in Laue
   data (`lambda = 2d sin(theta)`) and chi^2 has a strong resolution trend of
   its own, so a raw slope against lambda silently absorbs part of it. The fit
   bins by (resolution x lambda) and pools residuals centred within each
   resolution bin.
3. **Fit late.** It runs after the merge-stage outlier rejection in
   `aimless.cpp`, not inside `AnalyseSD`. The residual before final scaling and
   rejection is not the residual in the delivered data.
4. **Leave-one-out.** The deviation is of an observation from the mean of its
   *mates*, not from a mean it helped define.

With 1 and 3 wrong the correction was not self-limiting: on a dataset with a
flat residual it fitted exponents of -0.3 to -0.65 and *created* a wavelength
trend.

### Checking it on new data

It should be a no-op when there is nothing to correct. Verified on two datasets:

| dataset | residual | fitted exponents | outcome |
|---|---|---|---|
| dMPro-KB5 (C2, 15 packs, mult 3.4) | flat | -0.04 to +0.11 | chi^2 vs lambda unchanged to 2 dp |
| CuZnSOD (P6522, 10 packs, mult 11.5) | +0.23 across the band | 0.12 to 0.35 | chi^2 vs lambda flattened to -0.02 |

Merging statistics barely move either way — sigma enters the merged mean only
through the weights. The value is error estimates that mean what they say, for
refinement weights and resolution cuts, not better R-factors.

**Before trusting it on a new dataset, check the residual is a variance and not
a bias**: plot mean `I/<mates>` against lambda alongside chi^2 against lambda.
If the *means* trend, the scaling is at fault and inflating sigma would hide it.
Only if the means are flat and chi^2 trends does the error model own it.

A single power law cannot represent a non-monotone wavelength dependence (a
detector edge, a bandpass edge). If one turns up, `WavelengthGPRScale` is the
natural generalisation — the same fit applied to log sigma instead of log I.

---

## Lorentz correction on input (`LORENTZ`)

```
LORENTZ [<p>]            I' = I * sin^2(theta) / lambda^p

LORENTZ                  p = 0: geometric Laue factor, I' = I * sin^2(theta)
LORENTZ 4                time-of-flight form, I' = I * sin^2(theta) / lambda^4
(absent)                 no correction (the default)
```

**Off unless asked for.** Integration programs differ over whether they have
already applied it — LAUEGEN has not, LSCALE has, the MaNDi pipeline applies it
at integration — and applying it twice is as wrong as not applying it at all.
Nothing infers it, including `PROBE`: whether the correction is already in the
data is a property of the file, not of the radiation.

`sin(theta) = lambda/2d`, so `sin^2(theta) = lambda^2/4d^2`.

**`p = 0` and `p = 4` are the same physics booked differently, not two different
corrections.** For a Laue spot
`I ∝ Phi(lambda) * lambda^4 * |F|^2 / (2 sin^2 theta)`; LAUEGEN and LSCALE fold
the `lambda^4` into the wavelength normalisation curve and correct only the
geometric `sin^2(theta)`, while the TOF convention separates it out because the
spectrum is measured independently. Since `lambda^p` is a pure function of
wavelength the curve absorbs whichever is left in, so **the choice of power
barely matters** when a `LAUE` normalisation is in use: on LADI the two give
R-merge 0.829 and 0.828, and the fitted curve tilts to compensate (0.136 ->
0.137 across the band with `p = 0`, 0.254 -> 0.079 with `p = 4`). What the
keyword really supplies is `sin^2(theta)`, the only resolution dependence, which
no other term can absorb.

Parsed by `LORENTZ` in `keywords_aimless.cpp`: the bare keyword sets `p = 0`,
one number sets `p`; anything else (a name, or a second number) is a syntax
error. Applied in `MtzUnmrgFile::get_refs` (`mtz_unmerge_io.cpp`) immediately
before the input-scale block, to `I`, `sigI` and the profile-fitted pair, so it
precedes every other step. `s = hkl.invresolsq()` and `lambda` are both already
in scope there. Observations with no usable wavelength or resolution are counted
and reported. The control lives on `file_select` (`hkl_controls.hh`) alongside
`InputScale`, which is the same kind of on-read transformation.

### What it does and does not change

The factor is a **monomial** in lambda and d, so:

- its wavelength part is indistinguishable from the wavelength normalisation
  curve, which will absorb it;
- its resolution part is constant within a reflection, so it cancels from every
  per-shell merging statistic.

It therefore does **not** change the internal consistency of the scaling. What it
does change is the scale the merged intensities come out on — which is the point
— and the **weighting of the resolution shells in the overall statistics**, which
can be dramatic. On LADI the correction spans a factor of ~250 from 28 A to
1.8 A, and overall R-merge moves 0.444 -> 0.829 while the per-shell values stay
put. Do not read that as the correction making the data worse.

### Verification

On `test_data/ca_thio` under `ONLYMERGE` with `SDCORRECTION NOREFINE 1 0 0`, the
unmerged `I` and `SIGI` divided by the uncorrected run equal
`sin^2(theta)/lambda^p` to float32 round-off (max deviation 2e-7) for `p` = 0,
2.5 and 4. With the default `SdAdd` the `SIGI` ratio is not exact, and should
not be: the SD correction uses the reflection mean `<I>`, and the factor differs
between the mates of a reflection because their wavelengths do. With the
keyword absent, a full Chebyshev scaling run is byte-identical to the build
without the feature, MTZ timestamps aside.

The original `LORENTZ [LAUE | TOF | POWER <p> | NONE]` form (branch
`lawless_lorentz`) was also checked against the same correction applied by hand
in the converter: merged intensities agreeing to better than 1e-6 for 98.9 % of
reflections, signed mean offset -9e-07.

---

## What the input MTZ must contain

Laue data arriving from outside CCP4 routinely lacks things aimless assumes.
Three separate failures were hit feeding LAUEGEN `.mtz1` and laue-dials
`integrated.mtz` to POINTLESS and lawless, none of which give an obvious error:

| missing | symptom |
|---|---|
| `M/ISYM` column | POINTLESS reads the file as **merged**, collapses it (122 779 observations to 22 213) and silently drops the extra columns. This is what marks a file unmerged — `BATCH` alone is not enough. Write it as 1 throughout for unreduced indices. |
| batch headers | POINTLESS reports one batch regardless of the `BATCH` column. Records must exist, with `LDTYPE = 3`, a cell, and a non-zero `PHIRANGE` so `Batch::valid_phi` passes. |
| `HKL_base` dataset | reciprocalspaceship writes every column into dataset 0 with no base dataset; POINTLESS dies with `Dataset::pxdname, setid not found`. Base columns belong in dataset 0, data in dataset >= 1, and the batch `LBSETID` must point at the latter. |

Converters that get all of this right: `/Volumes/Finke_NMX/Mandi/CuZnSOD/aaron/lauenorm2mtz.py`
(LAUENORM ascii), and under `/Users/aaronfinke/LADI_files/TIM_2020/aaron/`,
`mtz1tomtz.py` (LAUEGEN `.mtz1`) and `addbatches.py` (laue-dials).

Also: **use a POINTLESS newer than 1.13.6**. The build shipped with CCP4 9 does
not pass the wavelength column through to its output, which makes `LAUE` fatal
downstream. 1.16.1 keeps it and says `Additional unrecognised columns passed
unchanged to output file`.

---

## Workflow for Laue data

### Wavelength pre-normalisation pass

Before the normal first-round and main scaling, aimless runs a dedicated wavelength-only pass:

1. Reflections selected by the same I/σ criterion as first-round scaling
2. `SetWavelengthOnlyMode(true)` — only Chebyshev coefficients are refined (BFGS sees zero gradient for ps, bs, ss, ds)
3. 5 cycles of BFGS to establish the wavelength normalization curve
4. `PrintWavelengthNormalization()` writes the curve to the log file
5. `SetWavelengthOnlyMode(false)` — full joint refinement resumes normally

**Why this ordering matters:** primary scale (per-batch) and wavelength scale are strongly correlated for Laue data (each batch sees the full wavelength spectrum). Refining wavelength first decorrelates them, giving better starting values for the subsequent joint refinement.

### Wavelength normalisation log output

The log shows, for each range:
- Log-coefficients `a_k`
- Table of `w(λ)` at 12 sample points across the range
- Reference wavelength marked with `<- ref`
- An ASCII line plot of `w(λ)` (via `WavelengthChebyshevScale::AsciiPlot`),
  with the reference wavelength drawn as a `:` column

### Wavelength normalisation XML output

`WavelengthChebyshevScale::asXML()` (surfaced through
`ScaleModel::WavelengthNormalizationXML()`) emits a `<WavelengthNormalisation>`
block to the XMLOUT file, written from `aimless.cpp` right after the log table.
It contains `<ReferenceWavelength>` and, per `<Range>`, the `<LambdaMin>`,
`<LambdaMax>`, `<Degree>`, `<LogCoefficients>`, and a `<Normalisation>` table of
21 `<point>` (`<lambda>`,`<w>`) samples.

### Wavelength normalisation gnuplot file (LAMBDANORM.plt)

`WavelengthChebyshevScale::GnuplotScript(title, version)` (via
`ScaleModel::WavelengthGnuplot()`) returns a self-contained gnuplot script
written by `aimless.cpp` to a file named **`LAMBDANORM.plt`** in the wavelength
pre-pass. Header comment (program/version, run title, `gnuplot -p LAMBDANORM.plt`
hint), explicit `set xrange`/`set yrange`, then per-range datablocks and a
`plot`. Each range is drawn **in full across the whole domain in its own
colour**, using that range's own polynomial (`evalRange`): **solid** within the
range's interval (`$LNs<ir>`, the used part) and **dashed** where the polynomial
is extrapolated outside its interval (`$LNd<ir>`, not used). `yrange` is taken
from the used portions only, so divergent extrapolations run off-screen and are
clipped; non-finite extrapolated points are skipped. A single range collapses to
one solid `w(λ)` line.
**No uncertainty band** — the Chebyshev fit carries no posterior covariance
(unlike the GP, whose LAMBDANORM.plt has a 1σ band). Both methods write to the same
`LAMBDANORM.plt` filename, but `NORMCHEBYSHEV` and `NORMGPR` are mutually exclusive
so only one path runs.

### Complete scaling workflow (Laue)

```
Initial scaling
  ↓
Wavelength pre-normalisation (5 cycles, WAVELENGTH params only)
  ↓
First-round scaling (CONSTANT scales, secondary off, symmetric tiles)
  ↓
Outlier rejection
  ↓
Main scaling (full model, secondary on, asymmetric tiles)
  ↓
Merge and output
```

With `LAMBDAONLY` the workflow collapses to just the wavelength pass:

```
Wavelength normalisation (REFINE CYCLES, WAVELENGTH params only)
  ↓
Apply ws-only scales (no outlier rejection)
  ↓
Merge and output (unmerged MTZ)
```

---

## Using Laue wavelength scaling

### Keywords

```
LAUE NORMCHEBYSHEV <degree> <lam_min> <lam_max>
LAUE NORMLAMREF <lambda_ref>
```

- `NORMCHEBYSHEV` — add a wavelength range (repeat for each range, up to 5)
- `NORMLAMREF` — reference wavelength; `ws(λ_ref) = 1.0` by definition

**Note:** both sub-keywords start with "NORM", but `keyIs()` only compares 4 characters. The parser disambiguates on character 5 (`C` vs `L`).

#### GPR (Gaussian-process) alternative

```
LAUE NORMGPR <lam_min> <lam_max>   # enable GP normalisation over this range
LAUE NORMGPRLENGTH <lengthscale>   # optional: fix GP length scale (Å); default auto
LAUE NORMGPRBINS <nbins>           # optional: number of training bins; default 50
LAUE NORMGPRMATERN                 # optional: Matérn-3/2 kernel; default squared-exp
LAUE NORMGPRPERRUN                 # optional: residual w(λ) per run, on top of the global curve
LAUE NORMGPRWEIGHT EXPECTED|MEASURED  # sample weights from expected (default) or measured σ
LAUE NORMLAMREF <lambda_ref>       # shared with Chebyshev
```

`NORMGPRBINS` is the *nominal* bin count — the width cap can add a few bins in
sparse regions, so the reported "training bins" may slightly exceed it. Fewer
bins is the lever if a fit still looks too free.
`NORMGPRLENGTH` is given in Å but the kernel works in `log λ`, so the value is
converted as `ℓ_x = ℓ / λ_ref`; the log reports both forms.

The `NORMGPR*` sub-keywords share the 4-char key `NORM` with `keyIs()`, so the
parser disambiguates on character 5 (`G`) and then on the **full token string**
(`NORMGPR` vs `NORMGPRLENGTH` vs `NORMGPRBINS` vs `NORMGPRMATERN` vs
`NORMGPRPERRUN`), since
`keyIs("NORMGPR")` would also match the longer variants. One range only (the GP
spans the whole `[lam_min, lam_max]`); no `degree`. Without an explicit length
scale, it is chosen by log-marginal-likelihood. See the GPR section above.

Typical GPR-only config:

```
LAMBDAONLY
LAUE NORMGPR 0.780 6.300
LAUE NORMLAMREF 1.0
OUTPUT UNMERGED
```

### Typical Laue configuration

```
LAUE NORMCHEBYSHEV 6 0.780 1.500
LAUE NORMCHEBYSHEV 6 1.500 6.300
LAUE NORMLAMREF 1.0
```

Two ranges handle the characteristic intensity discontinuity at the bandpass boundary.

### Other recommended keywords for Laue data

```
SCALES CONSTANT BFACTOR OFF   # one scale per dataset, no B-factor
ANOMALOUS OFF                  # Friedel pairs merged
SDCORRECTION NOREFINE          # no SD correction refinement
```

### `LAMBDAONLY` — wavelength-normalization-only mode

```
LAMBDAONLY
LAUE NORMCHEBYSHEV 9 2.8 3.8
LAUE NORMLAMREF 3.2
OUTPUT UNMERGED
```

`LAMBDAONLY` runs **only** the wavelength normalization and nothing else — no
primary/B-factor/secondary/detector scaling, and no outlier rejection at any
stage. `SCALEUSED` in the unmerged output is then purely the wavelength scale
`ws(λ)` (see the note below on what that column means); the full observation
count is preserved (zero rejections).

Flow when active:

1. `SetOnlyLambda()` sets `initialScale = roughScale = mainScale = false` and
   `onlyLambda = true` (so `OnlyMerge()` returns false — a wavelength scale
   model is still built).
2. Outlier policy forced to `SetNoreject()` for both scaling and merging.
3. SD-correction refinement turned off (unless `SDCORRECTION REFINE` explicit).
4. The Laue pre-normalisation pass runs with the **full** `REFINE CYCLES` count
   (not the fixed 5 used in normal mode), then scales are applied (`ws` only,
   `ps=bs=ss=ds=1`) and the unmerged MTZ is written.

**No `SCALES CONSTANT` needed:** if primary scaling reports insufficient
information but LAUE wavelength ranges are present, `ScaleModel::init` falls
back to constant primary scaling automatically so only the Chebyshev
coefficients refine. (Supplying `SCALES CONSTANT` explicitly also works.)

**Keyword-name caution:** `keyIs()` compares only the first 4 characters, so the
keyword must **not** collide with `ONLYMERGE` — both `ONLY…` forms map to the
same 4-char key `ONLY` and dispatch to whichever class is inherited first in
`InputAll`. This is why the keyword is `LAMBDAONLY` (`LAMB`), not `ONLYLAMBDA`.

### The unmerged output file

`writeunmerged.cpp` writes the **scaled** intensities, not the raw ones:

```cpp
data[ic++] = this_obs.kI();      // kI() = I_/gscale   -> the SCALED intensity
float g = this_obs.Gscale();
if (g != 0.0) g = 1.0f/g;
data[ic++] = g;                  // SCALEUSED = 1/gscale
```

so `I_out = I_in × SCALEUSED`. `SCALEUSED` records the factor that **was
applied**, not one still to apply — dividing by it a second time before
computing merging statistics roughly doubles R-merge.

`LAMBDA` is written back out whenever it was read in (`data_flags::is_lambda`),
as an optional column immediately after `TIME` in the column list and in both
the raw and summed-partials data paths. Without it, scaled Laue data could not
be re-scaled or analysed against wavelength without going back to the input file
and matching on `(h, k, l, M/ISYM, batch)`. The raw path's `ic == NumCol`
assertion guards the column/data ordering if further columns are added.

### LAMBDA MTZ column

aimless reads a per-reflection wavelength column (type R) as an optional column.
Three labels are accepted, tried **in this order of preference** and each matched
**without regard to case**:

| order | label |
|-------|-------|
| 1 | `LAMBDA` |
| 2 | `LAM` |
| 3 | `WAVELENGTH` |

The first one present in the file is used; the others are ignored even if also
present. So a file carrying both `Lambda` and `wavelength` uses `Lambda`.

If none is present, each reflection inherits its batch wavelength via
`Batch::Wavelength()`. When one is present, `obs.lambda()` returns the
per-reflection wavelength used throughout the scale model.

The chosen column is reported in the log:

```
Per-reflection wavelength taken from column Lambda
```

**Implementation** (`mtz_unmerge_io.cpp`): the logical column name stays
`LAMBDA` throughout the program — only the file-to-program mapping in
`MtzUnmrgFile::get_col_lookup` is affected. `CMtz::MtzColLookup` is still tried
first (exact match); only if that fails does the alias list
`WavelengthColumnAliases` get scanned via the local helper `ColLookupNoCase`,
which walks every column of every dataset comparing `StringUtil::ToUpper`
forms. On a hit, `CNL.label` is set to the actual file label so the log and
`column_labels::Label("LAMBDA")` report what was really used. No other column
gets alias treatment.

---

## Radiation type (`PROBE NEUTRON | XRAY`)

lawless exists because LSCALE did, and LSCALE was for neutron Laue as much as
X-ray. Its entire neutron provision was one switch, `POL_Type neutron`, whose
whole effect (`Daresbury_laue/doc/lsm.txt` §2.3) is `fP = 1.0`.

```
PROBE  NEUTRON | XRAY            (default XRAY)
PROBE  NEUTRON TOF | QUASILAUE   (default TOF)
```

The second axis is the **instrument**, not the radiation: time-of-flight
separates diffraction orders in time, so there is nothing to deconvolute; a
reactor quasi-Laue instrument does not, and would need the harmonic machinery
LAUENORM has and this program does not.

`PROBE` changes **defaults, guards and reporting only**. It never applies a
correction that cannot be seen in the log or overridden by another keyword,
everything it switches stays independently settable, and the log prints a block
naming every default it changed. With `PROBE XRAY` (the default) the output is
byte-identical to the same build without the keyword.

### What `PROBE NEUTRON` changes

| | Why |
|---|---|
| `ANOMALOUS OFF`, and not switched on automatically | Nuclear scattering has no anomalous signal outside a short list of isotopes (¹¹³Cd, Sm, Gd, ¹⁰B, ⁶Li, In). Without this, aimless turns anomalous on by itself whenever it thinks it sees one. `ANOMALOUS ON` overrides |
| polarization factor set to zero | `fP = 1` for neutrons. (`UpdatePolarizationCorrections` is not called from aimless, so this is defensive) |
| `SCALES BATCH` by default | Laue exposures are stationary, so φ is not a scaling variable and rotation smoothing has nothing to smooth over. The hook is `SCALES::setDefaultBatchMode()`, which switches any specification that did not choose a mode for itself; an explicit `BATCH`, `ROTATION`, `SPACING`, `BROTATION` or `CONSTANT` sets `ScaleSpecification::scalemodegiven` and always wins. This also turns a pre-existing abort into a working default: `SCALES BFACTOR ON` with no mode falls back to rotation smoothing over a φ range that does not exist, and the refinement dies in `samplemean()`. A run with one batch (each MaNDi pack becomes its own run, since `AutoSetRun` splits on non-contiguous batch numbers) is switched by `SetupScale` to one scale/B for the run, as `SCALES CONSTANT`, with a log line per run, rather than failing `ValidScaleModel`'s ≥2-batch test |
| radiation-damage wording becomes stability wording | Neutrons do not damage the crystal. The relative B-factor is *not* a dose correction; it is a relative resolution-dependent scale absorbing crystal slippage, centring and illuminated-volume drift |
| the "significant anomalous signal" warning is reworded, not suppressed | Nuclear scattering lengths are real except for a few resonant isotopes (¹¹³Cd, ¹⁵⁷Gd, ¹⁴⁹Sm, ¹⁵¹Eu, ¹⁰B, ⁶Li, ¹¹³In), so it is almost never anomalous scattering — but Friedel mates that disagree still mean something. See below |
| outlier rejections reported against 2θ | `REJECT` tests against the weighted mean, and for Laue data the weights vary systematically with λ and d, ie with 2θ. On CuZnSOD the rejection rate runs from 13.5 % in the 15–30° bin to 0.4 % at 90–105°, and switching rejection off moves the measured high-angle intensity deficit from −9.2 % to −5.1 % |

### Friedel mates are a wavelength-normalisation diagnostic, not an anomalous signal

Unlike X-rays, neutron scattering lengths are **real** for all but a handful of
resonant isotopes — ¹¹³Cd, ¹⁵⁷Gd, ¹⁴⁹Sm, ¹⁵¹Eu, ¹⁰B, ⁶Li, ¹¹³In. For everything
else `b''` is negligible and essentially flat across a thermal band, so there is
no edge to exploit and no anomalous signal to find. Cu and Zn, for instance,
have no usable imaginary part.

So aimless reporting "a significant anomalous signal" on neutron data is
reporting something real about the *data* and mislabelling its cause. Under
`PROBE NEUTRON` the message (`anomdistribution.cpp`, `ANOMALOUS_OFF_FOUND`) is
therefore **reworded rather than suppressed**: it says the difference is real,
that it is unlikely to be anomalous scattering, and that it should be read as a
scaling diagnostic.

**Why it is worth printing at all, rather than suppressing, is specific to
Laue** — and this is deliberately not in the log, which stays terse.

In a stationary Laue exposure `h` and `−h` essentially never both diffract: the
reciprocal lattice point sits on the wrong side of the Ewald construction. So
in a non-centrosymmetric group they come from **different exposures**, and each
satisfies the Laue condition at **its own wavelength**. That stacks three
independent error channels onto one statistic:

1. the wavelength normalisation, evaluated at two different λ;
2. absorption, along two different paths through the crystal;
3. inter-pack scale and B-factor error on top.

This inverts the X-ray rotation case, where Friedel mates are usually recorded
at the same wavelength minutes apart and a false anomalous signal points almost
exclusively at absorption. **For neutron Laue the wavelength curve is the first
suspect, not absorption.** That makes this arguably the sharpest single test of
the wavelength normalisation the program already computes — a neutron dataset
showing "anomalous signal", with no resonant isotope present, is telling you the
λ curve is wrong.

One consequence worth knowing: `ANOMALOUS OFF` merges I+ and I−, so the merged
data hide the discrepancy — but the analysis still runs and still reports it.
The diagnostic survives without keeping the split.

### Instruments this has been run on

| instrument | geometry | datasets | notes |
|---|---|---|---|
| MaNDi, SNS | TOF Laue, stationary exposures, spherical Anger-camera array | CuZnSOD, dMPro-KB5, hCAII-Cu | `PROBE NEUTRON TOF`; 2.1-3.9 A band |
| LADI-III, ILL | reactor quasi-Laue, **rotating crystal**, cylindrical image plate | TIM 2020 | `PROBE NEUTRON QUASILAUE`; 2.8-3.8 A band; C 1 2 1 |
| PCS, LANSCE (defunct) | TOF Laue, two-chopper system (thermal < 1.5 A, cold > 1.5 A) | ca_thio (P2₁), xylanase II N44D (P2₁2₁2₁) | `PROBE NEUTRON TOF`; 0.72-6.30 A band; reduced with d*TREK; Chebyshev needs two ranges split at 1.5 A |
| BioCARS, APS | pink-beam X-ray Laue | DHFR (P2₁2₁2₁), HEWL (P4₃2₁2) | `PROBE XRAY` (default); 0.95-1.30 A band; reduced with laue-dials |
| BioMAX, MAX IV | **monochromatic** X-ray rotation, 0.7293 A | thaumatin (P4₁2₁2) | regression test only: XDS -> POINTLESS -> lawless vs AIMLESS, merged I agree to 1.5e-5 sigma |

The lawless paper (arXiv:2611.28131) uses dMPro-KB5, the two TIM complexes
(2PG, PGH), ca_thio, xylanase, DHFR and HEWL as its Laue datasets, and
thaumatin as a monochromatic regression test.

LADI is the useful counterpart to MaNDi: the crystal rotates between exposures,
so the lab and crystal frames genuinely decouple, which the stationary MaNDi
packs never do. That makes it the right dataset for anything involving
`SECONDARY` or orientation.

---

### Checks after HKLIN is read

These are gated on **`LAUE`, not on `PROBE`** — monochromatic neutron data is
perfectly scalable and must not trip them.

- **No `LAMBDA` column with a `LAUE` keyword is a fatal error.** Without it
  `mtz_unmerge_io.cpp:1009` falls back to the batch header wavelength
  (`ALAMBD`), so every observation in a batch shares one wavelength and the
  normalisation has nothing to fit. Left to run it fails in two different bad
  ways: `NORMGPR` completes and hands back badly scaled data (R-merge 0.316
  against 0.223 on CuZnSOD) with only a misleading "length scale is at the lower
  search limit" note, and `NORMCHEBYSHEV` aborts much later on
  `assert(sigI > 0.0)` in `applyscales.cpp:72`. Stopping at the point of
  diagnosis is the only sane behaviour.
- Batches whose `LDTYPE` is not 3 (Laue) — a warning; the header may simply be
  unset.

Separately, `PROBE NEUTRON QUASILAUE` warns that harmonic deconvolution is not
implemented.

### Regression

Adding `PROBE NEUTRON` to the established configuration for CuZnSOD, dMPro-KB5
and hCAII-Cu gives byte-identical merged and unmerged MTZs, because those decks
already set `SCALES BATCH`/`CONSTANT` and `ANOMALOUS OFF` explicitly. Dropping
those explicit keywords and relying on the `PROBE NEUTRON` defaults reproduces
the same files again on all three. With `PROBE XRAY` (the default) every output
— MTZs, log, `SCALES`, `LAMBDANORM.plt`, `ROGUES`, `NORMPLOT`, `CORRELPLOT`,
`ANOMPLOT` — is byte-identical to the build without the keyword, once the MTZ
run timestamps are masked.

### Implementation

`Probe` (`probe.hh/.cpp`) is a **static** class, like `SelectI` in
`hkl_unmerge.hh`, so that reporting code deep in `printing.cpp` and
`radiationdamageanalysis.cpp` can ask what the radiation is without threading a
control object through every signature. It is set once in `aimless.cpp`
immediately after the `ANOMALOUS` controls, and every guard is gated on
`Probe::IsNeutron()`.

### Why an angle term is the next thing (`tools/`)

The four scripts in `tools/` are the measurement `PROBE` was built on. For
every unique reflection with ≥3 observations they compare each observation with
the leave-one-out mean of its symmetry mates; resolution is fixed within a
reflection, so a purely resolution-dependent error cancels and what survives is
a genuine systematic.

On CuZnSOD, dMPro-KB5 and hCAII-Cu the residual bias is a reproducible function
of **scattering angle**, about 9 % peak to peak, ~10σ against the null model in
`null_test.py`. A cubic in 2θ explains 53 %, 53 % and 24 % of the weighted bias
variance where a cubic in λ explains 31 %, 13 % and 33 %, and adding 2θ on top
of λ takes all three to 63–74 %. `SECONDARY 6` with real UB matrices moves the
high-angle deficit only from −9.2 % to −7.6 %: the spherical harmonics are in
the **crystal** frame, and a stationary exposure maps a lab-frame 2θ effect onto
a different part of that surface in every pack.

A post-hoc `g(2θ)` applied to already-scaled data makes R-merge *worse* by
0.5–1 % at every Chebyshev degree tried, because the batch scales, relative
B-factors and λ curve were fitted with the systematic present and have partly
compensated for it. The term has to be refined **jointly, inside the scale
model**, and judged on χ²/CC½/maps rather than R-merge.

Run `null_test.py` before believing any of the others.

---

## Comparing runs, and comparing with other programs

Statistics from different programs are not comparable, and neither are runs with
different error-model treatment. To compare anything with anything:

1. scale each candidate however it wants, writing `UNMERGEDOUT`;
2. re-merge **every** candidate's unmerged output through one identical pass —
   `ONLYMERGE` at a fixed `RESOLUTION` — and read the statistics from that.

For another program, get *its* unmerged output and put it through the same pass.
SCALA will do this with `OUTPUT AVERAGE UNMERGED`. Scripts:
`/Users/aaronfinke/LADI_files/TIM_2020/aaron/score_at.sh` and `stats.py`.

Three traps, each of which produced a wrong conclusion before being caught:

- **Mean(I)/sd(I) only compares between runs with the same SD treatment**, and
  it does *not* rescale by sqrt(chi^2). The same data gave 12.4 at chi^2 1.78
  unrefined and 4.0 at chi^2 0.89 refined — "corrected" values of 9.3 and 4.2,
  which should agree and do not. `SdB` and `SdAdd` are intensity-dependent, so
  refinement changes the *shape* of the error model, not just its scale. Compare
  on R-pim and CC(1/2).
- **Do not chase chi^2 = 1.** On LADI it could not be reached by any SD setting
  (`REFINE`, `FIXSDB`, `TIE SDB` all give 0.70 identically — `SdB` and `SdFac`
  are degenerate), and loosening `REJECT` to get there collapsed CC(1/2) from
  0.889 to 0.627. A sub-1 chi^2 is the expected signature of 4-sigma rejection
  truncating the deviation distribution at low multiplicity.
- **Overall R-merge is not comparable between files on different Lorentz
  scales.** A Lorentz factor is a monomial in lambda and d, so it cancels within
  a reflection and leaves per-shell statistics alone — but it re-weights the
  shells, and so moves the overall figure. Applying `sin^2(theta)` to the LADI
  data moved overall R-merge 0.109 -> 0.135 while every shell stayed put.

And a warning about completeness: on LADI, keeping all the weak data added 2 818
unique reflections whose **median merged I/sigma was -0.20**. Completeness
without information. Check the merged I/sigma of whatever a change adds.

---

## Key files

| File | Role |
|------|------|
| `scaletypes.hh/.cpp` | `WavelengthChebyshevScale` (log-Chebyshev); `WavelengthGPRScale` (Eigen GP fit, fixed lookup) |
| `scalemodel.hh/.cpp` | Integrates wavelength scale; wavelength-only mode; parameter management; GPR fit driver + fixed-correction application |
| `aimless.cpp` | Laue Chebyshev pre-pass + GP pre-pass (leave-one-out log-ratio sampling) before `FC.roughScale`; `LAMBDAONLY` wiring (apply ws-only scales, force no-reject) |
| `plotfiles.hh/.cpp` | `XMGRACE` and `GNUPLOT` writers for NORMPLOT/ANOMPLOT/CORRELPLOT/ROGUEPLOT (`.plt` = gnuplot) |
| `keywords_aimless.hh/.cpp` | `PLOT [NO]XMGR [NO]GNUPLOT`; `LORENTZ [<p>]`; `LAUE` keyword parser; NORMCHEBYSHEV/NORMLAMREF/NORMGPR* disambiguation; `LAMBDAONLY` keyword; `PROBE` parser and `SCALES::setDefaultBatchMode()` |
| `probe.hh/.cpp` | `Probe` — static radiation type and instrument class, from `PROBE NEUTRON\|XRAY [TOF\|QUASILAUE]` |
| `reject.hh/.cpp` | `RejectAngleStats` — outlier rejections counted against 2θ, active under `PROBE NEUTRON` |
| `printing.cpp`, `radiationdamageanalysis.cpp` | Radiation-damage wording becomes stability wording under `PROBE NEUTRON` |
| `tools/` | Leave-one-out bias diagnostics: `twotheta_probe.py`, `separability.py`, `null_test.py`, `twotheta_sim2.py` |
| `globalcontrols_aimless.hh` | `FlowControl::SetOnlyLambda()`/`OnlyLambda()`; `OnlyMerge()` excludes onlyLambda |
| `InputAll_aimless.hh` | Inherits `LAUE`, `LAMBDAONLY` into `InputAll` |
| `hkl_unmerge.hh/.cpp` | `lambda_` on `observation_part` and `observation`; `store_part` passes lambda |
| `mtz_unmerge_io.cpp` | Reads the wavelength column, accepting `LAMBDA`, `LAM` or `WAVELENGTH`, case-insensitively and in that order of preference (`WavelengthColumnAliases` / `ColLookupNoCase` in `get_col_lookup`); falls back to the batch `ALAMBD` when none is present, which `aimless.cpp` makes fatal under `LAUE`; substitutes the batch number for φ if there is no ROT column |
| `writeunmerged.cpp` | Unmerged output; writes scaled I with `SCALEUSED = 1/gscale`, and `LAMBDA` when present |
| `hkl_controls.hh/.cpp` | `file_select` — the `LORENTZ` control, next to `InputScale` |
| `hkl_datatypes.hh/.cpp` | `Batch::HtoSr0` — diffraction vector, takes the per-observation wavelength for Laue; `Batch::Ldtype()` |
| `hkl_unmerge.cpp` | `CalcSecondaryBeams` and friends — pass `observation::lambda()` down to `HtoSr0` |
| `sdctypes.hh/.cpp` | `SDcorrection` — the `(lambda/lambda_ref)^SdLam` factor, applied in `Correct(observation&, Iav)` |
| `sdmodel.hh/.cpp` | `SDmodel::FitLambdaSDcorrection` — per-run wavelength exponent from binned chi^2 |
| `columnlabels.hh/.cpp` | `col_lambda` column index; `is_lambda` flag in `DataFlags` |
| `openinputfile.cpp` | Registers LAMBDA as optional MTZ column |
| `CMakeLists.txt` | Build configuration with source-tree headers and CCP4-9 dylibs; target `lawless` |
| `CMakePresets.json` | All library paths for debug/release builds |
| `.vscode/` | VSCode tasks, settings, IntelliSense config |
| `test_data/run_aimless.sh` | Test script for `combined_sorted.mtz` |
| `gui/ccp4i/` | ccp4i task (`tasks/`, `templates/`, `scripts/`, `modules.def.in`); `install.sh` copies into `~/.CCP4`, never into CCP4. Template writes each keyword on one line: the keyword reader does not join `-` continuations (`resolution -` silently loses limits, `exclude batch -` is a syntax error). Multi-part lines (`RESOLUTION_KEY`, `REFINE_KEY`, `SCALES_KEY`, `SD_KEY`, `OUTPUT_TYPE_KEY`) are built in `lawless_run`. Tested headless with `ccp4ish -r <jobdef> -project <p>` under a fake `HOME` |

---

## Notes

- All existing monochromatic functionality is unchanged; `ws = 1.0` when `LAUE` keyword is absent.
- `NormaliseParameters()` returns early when `nprimaryscale == 0` (e.g. `SCALES CONSTANT`) to avoid an assertion on `scalenormbatch`.
- `ScaleModel::init` builds the wavelength scale even if primary `setup()` reports `status < 0`, by falling back to constant primary scaling (enables `LAMBDAONLY` without explicit `SCALES CONSTANT`).
- `FormatSave`/`Restore` on `WavelengthChebyshevScale` handle persistence in aimless checkpoint files (note: save format stores log-coefficients `a_k`).
- User-visible changes go in `CHANGELOG.md` (Keep a Changelog format) under `[Unreleased]`; at a release, rename that heading to the version, bump `version.hh` to match, and tag `v<version>` (annotated, message `lawless <version>`).
