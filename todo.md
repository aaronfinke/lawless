
## To do

- **No angular correction is implemented, and this is settled.** `SCALES ...
  TWOTHETA` was written, tested on all three MaNDi datasets and reverted. It
  reduced R-merge and raised CC(1/2) on two of three and was demonstrably not
  fitting noise (null control 4-6 % against 39-55 % real), but no physical
  generator could be named: the Lorentz factor is a monomial so no error in it
  can make a lambda x d interaction, thermal diffuse scattering is a function of
  sin(theta)/lambda and cancels, detector efficiency is wavelength only, and
  crystal absorption is `SECONDARY`'s frame. The implementation is on the tag
  `twotheta-abandoned` (local only). Reopen only on an instrument whose crystal
  rotates.

- **Per-panel scale (`SCALES ... PANEL`)** — what the MaNDi "2theta" residual
  turned out to be. On CuZnSOD and dMPro-KB5 a per-bank offset beats a smooth
  2theta curve by a wide margin (dMPro Mantid prf: dchi2 1091 / 39 dof for banks
  beyond 2theta, 26 / 3 dof for 2theta within banks), and the offsets reproduce
  across alternate-run halves (r 0.96-0.98). Swapping the integration method
  under fixed scale factors removes the smooth 2theta term (dchi2 408 -> 27) but
  not the bank pattern, so this corrects the reduction, not the physics. dMPro
  also has three banks low by 18-69 % under both integrations (28, 33, 53),
  fine on CuZnSOD: broken, not miscalibrated. Results and scripts:
  `~/twotheta_instrument_check/t3/` (`T_mpro*`, `H_mpro*`).

  *Input first:* the DIALS reflection table has `panel`, but no MTZ carries it.
  xia2N is moving to `dials.export`, which writes XDET/YDET but no PANEL, and
  `finish_unmerged_mtz` only sees the MTZ. Add PANEL (type I) either in
  `dials.export` or by reading the `.refl` in the finishing step; record the
  panel-name order in the MTZ history. Check POINTLESS 1.16.1 passes it through.

  *Model:* `ws_panel = exp(a_p)`, one `a_p` per panel **shared by all runs**
  (per-run x panel is ~600 parameters on dMPro and trades against the batch
  scales). Log form for positivity and `dws/da_p = ws`. No panel x lambda term
  (dchi2 152 / 40 dof on dMPro). New `PanelScale` in `scaletypes`, parameter
  type `PANEL` after the wavelength block, `GetLargeShift`, `FormatSave`.

  *Overfitting guards:* geometry is already refined upstream, so the term must
  only absorb what is left and must switch itself off when nothing is.
  1. Restrain each `a_p ~ N(0, tau^2)` via the `TIE` machinery (template: the
     existing `TILE` detector scales). `tau` given, or estimated as
     `var(a_hat) - mean(se^2)` (empirical Bayes; ~0.03 on dMPro without the bad
     banks), going to 0 on data with no panel effect.
  2. Weighted mean of `a_p` held at 0 (restraint or renormalise per cycle, as
     `NormaliseParameters`), else degenerate with the batch scales.
  3. Panels under ~200 observations fixed at 1.
  4. `|a_p| > 3 tau` or a deficit over ~15 %: do not correct, warn and point at
     `EXCLUDE PANEL n`. A panel that far off is broken.
  5. GPR ordering: the GP is fixed after its pre-pass, so panel effects leak
     into it. Fit GP, refine panels jointly in main scaling, refit GP with
     panels divided out (as the per-run residual already does through
     `GPRWavelengthScaleAt`).
  6. Always log a split-half check (offsets from final residuals on odd vs even
     runs, their correlation; cf. `bankhalf.py`) and a null-model comparison.
     Judge on CC(1/2) and held-out chi^2, not R-merge.

  *Phases:* 0. read `PANEL` as an optional column (like `LAMBDA`) and print a
  per-panel bias table in the log, no correction - this alone catches dMPro's
  bad banks and cannot overfit. 1. the restrained correction. Accept only if
  split-half r >= 0.8, CC(1/2) rises on CuZnSOD and dMPro, fitted `tau` ~ 0 on
  a null dataset, and byte-identical output without the keyword.

- **Look into a beamstop shadowing correction (or at least a 2theta cut).** On
  the NMX McStas rubredoxin simulations (19 orientations, all predictions to
  1.8 A, `/Volumes/Finke_NMX/nmx_mcstas/lp_test/merge_calc`, 2026-11-25) a
  6LiF beamstop 5-15 mm behind the sample shadows 2theta < ~35 deg: integrated
  I is 0.1-6 % of truth below 30 deg and ~44 % at 30-35 deg. Spotfinding never
  sees these, but `integration_type=calculated` integrates them with confident
  sigmas. Left in, they take CC(1/2) from 0.961 to 0.867 and R against the
  McStas F^2 from 0.23 to 0.50, and drive `SDCORRECTION REFINE`'s SdAdd to its
  1.0 bound. The 2theta rejection report shows it (profile intensities: 4.5 %
  rejected at 0-15 deg, 1.3-2.0 % at 15-45, 0.03 % above 75) but REJECT
  removes only 37 of 2416 observations below 30 deg, so the report is a
  diagnostic, not a filter. Currently cut before lawless, on the DIALS side
  (angle between s0 and s1). Options, cheapest first: `EXCLUDE TWOTHETA <min>
  [<max>]` (2theta from LAMBDA and d is already computed per observation for
  `RejectAngleStats`, reject.cpp:351); a per-observation shadow mask from the
  beamstop geometry (needs XDET/YDET and PANEL in the MTZ, see the per-panel
  item above); a fitted transmission T(2theta, azimuth) for a partial shadow,
  which unlike the abandoned `SCALES ... TWOTHETA` has a named physical
  generator. Real NMX data will have a beamstop too, so this is not only a
  simulation artefact.

- **`SECONDARY` on by default under `PROBE NEUTRON` when UB is present** — for a
  1 mm crystal in D₂O the attenuation is μ ≈ 0.195 mm⁻¹ hydrogenous, 0.071 mm⁻¹
  perdeuterated, dominated by the incoherent cross section of hydrogen
  (80.3 barn against 0.33 barn for absorption). That is a 13 % (5 %)
  transmission spread across orientation, which is real and is `SECONDARY`'s
  job. It needs a guard that refuses to fit 48 coefficients when the batch
  headers carry an identity UMAT. Note the *wavelength dependence* of that
  absorption is negligible — the 1/v term is ~1 % of μ and transmission changes
  0.2 % across a 2.1–3.9 Å band — so a λ-dependent secondary surface is not
  worth building.

- **Update wavelength normalisation during scaling refinement** — investigate whether continuing to update the wavelength normalisation throughout determination of the scaling parameters (including the pre-pass) improves overall statistics, versus fixing `ws(λ)` after the pre-pass and holding it constant during joint refinement. (Applies to both the Chebyshev pre-pass and the new GPR pre-pass, which currently fixes `ws(λ)` after fitting.)

- **GPR refinement / hyperparameters** — the GPR (`LAUE NORMGPR`) is implemented as a fixed non-parametric pre-pass (see "Gaussian-process wavelength normalisation"). `σ_f` and a noise-inflation factor are now optimised jointly with the length scale, and merging statistics have been compared against the Chebyshev model on `ca_thio` (they agree). Possible follow-ups: full marginal-likelihood *gradient* optimisation instead of the 3-D grid search; a proper CC½/half-dataset comparison; the held-out χ²/n is still ~2, suggesting the bin variances remain slightly optimistic (samples from the same reflection are correlated across bins) — a per-reflection random effect would tighten this.

- **Fit SDLAMBDA after rebuilding, on more datasets** — the wavelength term in
  the SD correction (`SDCORRECTION SDLAMBDA`) is self-limiting on the two
  datasets it has been run on (one with a wavelength residual, one without),
  but both are MaNDi. A non-monotone residual would defeat the single power
  law; see the SDLAMBDA section for what to check first.

- **Per-run GPR on a dataset that actually drifts** — `NORMGPRPERRUN` is
  implemented and regression-clean, but the only dataset it has been run on
  (CuZnSOD, 10 packs) has no per-run spectral drift: per-run `σ_f` comes out at
  0.002–0.018 in log space against 1.66 for the global fit. It has therefore
  never been exercised against a real non-flat residual.

- **The LADI internal-consistency gap is unexplained.** On the TIM 2020 data,
  lawless from raw LAUEGEN matches LSCALE+SCALA per resolution shell and leads
  on completeness and multiplicity, but trails on R-pim and CC(1/2) overall
  (0.199 / 0.915 against 0.091 / 0.982 at 2.53 A, SD refined both sides). Two
  candidates were tested and cleared: nothing is lost in conversion (the
  permissive file contains 100 % of LSCALE's observations), and the wavelength
  model is not the difference (GP and a 10-coefficient Chebyshev agree to 5 %).
  Absorption remains untested — see below.

- **`SECONDARY` on LADI needs the orientation problem solved first.** `U` fits
  per image from the Laue condition to machine precision, but `lambda =
  -2(s0.q)/|q|^2` is invariant under rotation about the beam, so each image's
  azimuth is undetermined and a per-image `U` would put every exposure in a
  different crystal frame. Tying the images through the `.ldm` SPINDLE angles
  did not converge (median |dlambda| 0.51 A against 0.000 free). The proper fix
  is to use the `XF`/`YF` spot positions with the cylinder geometry (`CTOF`,
  `TWIST/TILT/BULGE`) to break the degeneracy. Converter work, not a lawless
  change.

- **A detector-position systematic is present on LADI and is not the flat-panel
  approximation** (branch `lawless_cylinder`, plan only, no commits). Leave-one-
  out bias against the cylinder-axis coordinate is a symmetric arch peaked at
  the centre: rms 8.1 % for laue-dials (85 flat panels) and **16.6 % for LAUEGEN
  with true cylindrical support**, against null controls of 1.3 %. So the
  approximation is not the cost. The shape points at obliquity — LSM's
  `fOb = exp(ut/cos 2theta)`, which neither pipeline applied. If built, the term
  wanted is a low-order curve in the height coordinate pinned at the centre, not
  a general 2D surface.

- **Harmonic deconvolution (`LAUE MULTIPLES`) for reactor quasi-Laue** — lawless
  has none; `mtz1tomtz.py` drops `MULT > 1` (LSCALE `MULTIPLES 0`). On LADI
  TIM 2020 that is 1 348 of 156 744 spots (0.9 %), all with `MINHARM >= 3`
  (forced by the 2.8-3.8 A band), median lambda 3.62 A against 3.23 A for
  singles. Expected gain is low-resolution completeness; measure the per-shell
  distribution of the multiples first. TOF (MaNDi) does not need this.

  *How LSCALE does it* (`lib/src/lsm_multiples_deconv.f`, `lsm_multfun_f.f`):
  refine scales on singles only; afterwards group all observations by unique
  nodal index h0 (multiples store hkl and lambda of the *lowest* harmonic
  present, so lambda_n = lambda*MINHARM/n); one equation per observation,
  `I_obs = sum_n J_n / SC(lambda_n, d_n, ...)`, systematic absences dropped;
  solve weighted 1/sigma^2 with `J = F^2` for positivity (LSQMQL), sigma from
  the inverse normal matrix; needs NEQN >= NTERMS. Singles are used as equations
  but then output with their *own* value; recovered harmonics are appended as
  scaled pseudo-observations with lambda = 0, MULT = 0. It also temporarily
  extends the last normalisation range to the data's max lambda and re-refines.
  Do not copy: the F^2 positivity bias, the inconsistent use of singles, raw
  sigmas, or the range extension (Chebyshev runs away outside its range).

  *Plan:*
  0. **Predict harmonics from geometry**, as careless does
     (`careless/utils/laue.py:expand_harmonics`): from hkl, lambda, the band
     `[lam_min, lam_max]` and dmin, enumerate every n*h0 that diffracts into the
     spot. This makes the feature integrator-agnostic (LAUEGEN, laue-dials).
     `MULT`/`MINHARM`/`MAXHARM`, when present, are read optionally (register like
     `LAMBDA`) and used only as a cross-check against the prediction. Requires
     exactly one row per spot: if an integrator writes one row per harmonic,
     group by (batch, nodal index) first, as careless does via `harmonic_id`.
     Divert spots with more than one predicted component into a separate
     `HarmonicMultiples` store at read time so they never enter
     `hkl_unmerge_list`. Without `LAUE MULTIPLES`: drop with a count
     (byte-identical). Check POINTLESS 1.16.1 passes the columns through.
  1. Deconvolute late (after merge-stage rejection and SD correction), scale
     model fixed. Group key = asu(h0) (+ sign if anomalous). Component scale via
     `ScaleModel::ScaleFactor(jscale, obs', n^2 * s0^2)` with obs' a copy at
     lambda_n: harmonics share the diffracted beam (lambda_n * n q0 = lambda q0),
     so secondary/detector are common and only B and ws differ. Include singles
     as equations `kI = J_n` and solve the group jointly by weighted linear LSQ
     with a **Wilson prior as ridge regularisation** (prior mean and variance
     from <I> in the component's resolution shell; closed form, Eigen). This
     replaces LSCALE's hard NEQN >= NTERMS rejection: underdetermined groups
     (1 eq/2 terms etc.) still get an estimate. But there the answer is mostly
     prior, so withhold from output any component whose posterior sigma is not
     well below the prior sdev (log the counts, 1/2, 2/3, 3/4 as LSCALE). No
     positivity constraint. With no multiples and a negligible prior the solve
     reduces to the weighted mean; keep the prior off for multiple-free groups
     so the regression stays byte-identical. Also reject out-of-normalisation-
     range components. A component beyond the resolution cut stays an unknown
     but is not output.
  2. Recovered J_n into `MergedList`; R-merge/CC(1/2) from singles only; separate
     table of recovered reflections by shell, plus XML. Unmerged output: exclude
     multiples by default (no single SCALEUSED). Point the `PROBE NEUTRON
     QUASILAUE` warning at the keyword.
  3. Validate: synthetic multiples from a singles-only set (pulls ~ N(0,1));
     hold out singles of harmonics and compare; compare with LSCALE
     `MULTIPLES 1` and against careless (`careless poly`, installed in
     `~/miniforge3/envs/careless`) through the common ONLYMERGE pass; check
     merged I/sigma of what is added; regression byte-identical without the
     keyword.

  *Later, not first:* use multiples in the scale refinement itself (model
  `I = sum_n g_n J_n`, deriv `sum_n dg_n/dp J_n`). Needs `ScaleObs` to accept
  non-singleton observations (it asserts `IsSingleton()`); not worth it at
  0.9 % of spots until the simpler version shows a low-res completeness gain.
  careless does this natively (variational, Wilson prior, harmonics summed in
  the likelihood).

  *Open:* joint solve vs LSCALE's "singles keep their own value"?
  Pseudo-observations in unmerged output? Threshold for "posterior sigma well
  below prior sdev"?

- **Constant-scale fallback silently drops the wavelength normalisation
  (lawless-only).** *Fixed on branch `fix-gpr-constant-fallback` (2de7723): the GP curve is
  now applied in the fallback. Still open: smooth scaling needs a ROT column
  (upstream rule), so ROTATION on laue-dials stills is a constant scale + GP.* When primary scaling has insufficient information (seen with
  `SCALES ROTATION SPACING 1` on laue-dials stills, where upstream reports "run 1
  has insufficient information for smooth scaling"), the lawless fallback in
  `scalemodel.cpp` (~l. 80) logs "using constant primary scale with wavelength
  normalization only". With `NORMGPR` the GP curve is fixed, so the only free
  parameter is the constant scale, and the upstream "No scaling done, only one
  parameter" path in `aimless.cpp` skips the scaling step: the GP is fitted and
  printed but never applied (SCALEUSED = 1 for every observation; output
  byte-identical to a run with no `LAUE` line). `SCALES CONSTANT` with `NORMGPR`
  hits the same path. Fix: apply the fixed GP curve even when no parameter is
  refined (or refuse with an error), and never print the fallback message unless
  the normalisation is actually applied. Repro: SBGrid 1117 DHFR,
  `~/Documents/lawless_ms/section4/scratch_dhfr/{rx14,rx14_nolaue,gp_*}`.

- **Batch scales run away to zero; `ASSERT (sd > 0.0)` crash (inherited from
  aimless).** With `SCALES BATCH` (+/- BFACTOR) on SBGrid 1117 DHFR (pink beam,
  steep short-lambda spectrum edge), per-image scales spread ~100x, B to -48,
  thousands of "g too small" / "ScaleObs: non-positive scale" messages, CC(1/2)
  ~0. Unmodified CCP4 aimless 0.8.2 gives identical numbers on the same
  (pre-normalised) input, so the runaway is upstream; LSCALE also diverges on the
  same trigger (images 1-4: image scales 288/2639/310, B to -1001). Excluding
  images 1-4 stops the gross runaway, but "g too small" persists. With lawless
  Laue normalisation (`NORMCHEBYSHEV 9` or 6, or `NORMGPR` on lambda >= 1.03
  filtered input) scales reach ~1e-19 and the run aborts at
  `selectedobservations.cpp:355` (`ASSERT (sd > 0.0)`, upstream code; the crash
  itself was only seen in lawless runs). Fix: restrain or floor batch scales /
  detect divergent batches and drop them, and fail gracefully instead of
  asserting. Repro dirs: `section4/scratch_dhfr/{bx14,l103b,rx14_cheb}`,
  plus `NORMCHEBYSHEV 9 0.95 1.15` with `SCALES BATCH BFACTOR ON` on
  `~/test_laue_data/1117/dials_sbgrid/integrated_batches.mtz`.
