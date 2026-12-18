# Changelog

User-visible changes to **lawless**, newest first. lawless is the Laue branch of
aimless; changes to aimless itself up to the fork (0.8.3) are in the release
notes in `aimless.html`.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Each version is tagged `v<version>` in git, and `version.hh` carries the same
number.

## [Unreleased]

## [0.1.8] - 2026-12-18

### Fixed
- **`SDCORRECTION ... SDLAMBDA` was fitted to the uncorrected sigmas.** The
  wavelength exponent was fitted from the scaled sigma before the SdFac, SdB
  and SdAdd correction. SdB and SdAdd act on the intensity, which varies with
  wavelength through the spectrum, so the trend it fitted was not the trend of
  the delivered sigmas: on LADI-III data the exponent had the wrong sign and
  steepened chi^2(lambda), and on data without a trend it added one. The
  residuals are now taken from the SD-corrected observations, as merged.
- **`SDLAMBDA` changed the overall sigma level.** SdFac is not refitted after
  the wavelength term, so the reference wavelength (`NORMLAMREF`) set the
  overall level of sigma, and with most data far from it <I/sigma> was
  inflated. The term is now normalised to leave the overall chi^2 unchanged,
  by moving its reference wavelength, which the log reports as `lambda_0`.
  Output without `SDLAMBDA` is unchanged.

### Added
- **A ccp4i task for lawless** (`gui/ccp4i/`). `gui/ccp4i/install.sh`
  installs it into `~/.CCP4`, with no change to the CCP4 installation and no
  rebuild of CCP4. It appears as "Scale Laue or Neutron Data (Lawless)" under
  Data Reduction and Analysis. It covers the wavelength normalisation
  (Chebyshev or GP), `PROBE`, `LORENTZ`, `LAMBDAONLY`/`ONLYMERGE`, scale model,
  SD correction including `SDLAMBDA`, and plot options. POINTLESS can run
  first and ctruncate after. Inputs are checked before running. See
  `gui/ccp4i/README.md`.
- **Documentation website** at <https://aaronfinke.github.io/lawless/>,
  built with MkDocs Material from `docs/` and deployed by GitHub Actions on
  every push to `main`. It brings the README, `lawless.md` and the aimless
  documentation together in one place: installation, preparing the input MTZ,
  the Laue workflow, a guide to each Laue and neutron feature, a reference for
  every keyword, and the scaling algorithm, partials and outlier appendices,
  with the equations typeset.
- **The lawless preprint** ([arXiv:2611.28131](https://arxiv.org/abs/2611.28131))
  is cited in `CITATION.cff`, the README and the documentation.

## [0.1.7] - 2026-11-15

### Fixed
- **The Chebyshev wavelength normalisation is reported after scaling.** The
  log table, the XMLOUT block and `LAMBDANORM.plt` showed the coefficients from
  the wavelength-only pre-pass, although scaling refines them further, so the
  reported curve was not the one applied. The pre-pass values are still
  printed, labelled as starting values. With no scaling after the pre-pass
  (`ONLYLAMBDA`, `ONLYMERGE`) they are final and are reported there.
- **`LAUE NORMGPR` was silently not applied when the scale model had nothing to
  refine.** If primary scaling cannot be set up (for example `SCALES ROTATION`
  on a file without a ROT column, where smooth scaling is refused) or is
  `SCALES CONSTANT` with no B-factor, lawless falls back to merging only. The GP
  curve was still fitted and printed, but no scaling stage ran to apply it, so
  the output was unscaled (SCALEUSED = 1) while the log said the wavelength
  normalisation was in use. The fixed GP curve is now applied in that case, and
  the log says so.

## [0.1.6] - 2026-11-03

### Changed
- **lawless is now licensed under the BSD 3-Clause License**, copyright Phil
  Evans and Aaron Finke, replacing the CCP4 Program Suite Licence. See
  `LICENSE`. Files carrying their own copyright notice keep their own terms;
  `COPYING` lists them.
- Releases are archived on Zenodo with a DOI. `CITATION.cff` gives the
  citation metadata, also shown by GitHub as "Cite this repository".

### Removed
- The residual-systematic diagnostic scripts in `tools/`. They are post-hoc
  analyses of lawless output, beyond the scope of the program.

No change to the program's behaviour: results are identical to 0.1.5.

## [0.1.5] - 2026-11-03

### Changed
- **The default build is now optimised, about 12 times faster.** The
  `default` CMake preset, which the VSCode build task uses, was a Debug build;
  it is now the same as `release`, and a `cmake` with no build type gives it
  too. Assertions stay on in optimised builds. A Debug build is the new
  `debug` preset, in `build-debug/`. Optimised and Debug builds agree to
  rounding (about 1e-5 relative in merged intensities), not bit for bit.

### Fixed
- **OpenMP was never enabled on macOS**, so `REFINE PARALLEL` did nothing.
  Apple's compiler needs Homebrew's `libomp`, which CMake now finds by itself,
  and the link failed even when it was found. CMake warns if it is missing.
- **An HKLIN that cannot be read is now a fatal error at once.** A file with
  no batch headers (eg laue-dials `integrated.mtz`, written by
  reciprocalspaceship) was silently skipped, and the run went on with no data:
  under `LAUE` it then stopped claiming there was no wavelength column, even
  when there was one. The error now says the batch headers are missing.

## [0.1.4] - 2026-11-02

### Changed
- **lawless builds on macOS from Homebrew packages, without a CCP4
  installation.** The TNT/JAMA headers, which only CCP4 supplied, were
  included but never used, and are no longer needed. clipper, libccp4, mmdb2,
  boost and Eigen now all come from Homebrew; cctbx still comes from conda. A
  CCP4 installation, if present, is still used, with identical output. See
  "Building" in `README.md`.
- A C++14 compiler is required, for Homebrew's Eigen 5.

## [0.1.3] - 2026-10-30

### Fixed
- **`SCALES BATCH` no longer aborts on runs with a single batch.** Laue files
  in which every exposure (pack) has its own non-contiguous batch number, as
  DIALS writes for MaNDi, are split into one run per batch, and BATCH scaling
  stopped with "run 1 has no useful batch information for BATCH scaling". A
  single-batch run now gets one scale (and B-factor, if requested) for the
  run, as `SCALES CONSTANT` would give it, and the log says so for each run.
  This also makes the `PROBE NEUTRON` default (`SCALES BATCH`) work on such
  files.
- **`SECONDARY` and `ABSORPTION` no longer require a non-zero batch phi
  range.** The secondary-beam geometry uses only each observation's `ROT` and
  the batch orientation, so stills, which legitimately have a zero range, were
  refused for no reason. They now need a `ROT` column and valid orientation
  instead; without `ROT`, phi is taken from the batch number and the geometry
  would be wrong.
- **Chebyshev wavelength normalisation with more than one range refined with
  a wrong gradient.** `ws(lambda)` is normalised at `NORMLAMREF`, so it depends
  on the coefficients of the reference wavelength's range wherever `lambda`
  lies, but those derivatives were set to zero for observations in the other
  ranges. On `ca_thio` with two ranges, re-merged through one identical pass,
  R-merge goes 0.345 -> 0.341 and CC(1/2) 0.917 -> 0.924. Single-range runs
  are unchanged.
- A Chebyshev model restored from a file, with `NORMLAMREF` outside every
  range, was scaled by a factor e.
- `LAUE NORMCHEBYSHEV` now rejects a range with `lam_min >= lam_max`, ranges
  that overlap (ranges may touch) and a negative degree, and warns about a
  degree above 10. A warning is given when `NORMLAMREF` lies outside every
  range, since the curve is then not normalised to 1 anywhere.

## [0.1.2] - 2026-10-22

### Changed
- **The build no longer depends on paths on the author's machine.** CMake now
  searches for every dependency. On Ubuntu 24.04 it builds from distribution
  packages alone. On macOS it uses the libraries from a CCP4 installation,
  cctbx from conda and boost from Homebrew; the clipper, libccp4 and mmdb2
  headers, which CCP4 does not install, come from Homebrew (brewsci/bio) or
  from the CCP4 source tarballs. Locations can be given with `CCP4_DIR`,
  `CCP4_SRC` and `CCTBX_DIR`. See "Building" in `README.md`.
- CMake 3.16 or newer is required (3.21 to use the presets).

### Fixed
- `cmake --install` on macOS produced a binary that could not find
  `libcctbx.dylib`.
- Builds against recent boost (1.92 tested), where `boost/timer.hpp` is
  otherwise an error.

## [0.1.1] - 2026-10-21

### Changed
- **GP wavelength normalisation now weights its training samples by the
  expected standard deviation, not the measured one** (`LAUE NORMGPRWEIGHT
  EXPECTED`, the new default). Where σ grows with I, measured weights favour
  observations that came out low by chance, so the binned ratios became
  harmonic means biased low and `w(λ)` oscillated. On simulated data this gave
  CC½ below 0.4; with expected weights it is 0.95–0.98. On real data from
  MaNDi, LADI-III and others the results are essentially unchanged.
- The binary is now named `lawless` (`build/lawless`). A `build/aimless` symlink
  is made for local compatibility.

### Added
- `LAUE NORMGPRWEIGHT EXPECTED | MEASURED`. `MEASURED` reproduces the 0.1.0
  weights exactly. The default rarely needs to be changed.
- A log warning when the GP noise inflation factor reaches the upper limit of
  its search grid.

### Documentation
- `lawless.md`: `LORENTZ` described in the overview, the scale model and the
  unmerged output; `NORMGPRWEIGHT` added; parameters that rarely need changing
  are marked as such.

## [0.1.0] - 2026-10-19

First release of lawless, forked from aimless 0.8.3. With no `LAUE` keyword,
monochromatic data are scaled exactly as by aimless.

### Added
- **Wavelength normalisation** `w(λ)` as a factor in the scale model, through
  the `LAUE` keyword:
  - `NORMCHEBYSHEV <degree> <lam_min> <lam_max>`: a Chebyshev polynomial in
    log space, up to 5 ranges, refined with the rest of the scale model after
    a wavelength-only pre-pass;
  - `NORMGPR <lam_min> <lam_max>`: a Gaussian process fitted once in a
    pre-pass and then held fixed, with `NORMGPRLENGTH`, `NORMGPRBINS` and
    `NORMGPRMATERN` options;
  - `NORMGPRPERRUN` (experimental): a residual `w(λ)` for each run on top of
    the global curve;
  - `NORMLAMREF <lambda_ref>`: the wavelength at which `w = 1`.
- `LAMBDAONLY`: fit and apply the wavelength normalisation only, with no other
  scaling and no outlier rejection.
- A per-observation wavelength column, read from `LAMBDA`, `LAM` or
  `WAVELENGTH` (any case). It is required with `LAUE`, and missing it is now a
  fatal error.
- `SDCORRECTION ... SDLAMBDA [<scale>]`: a fitted wavelength term
  `(λ/λ_ref)^SdLam` in the SD correction.
- `PROBE NEUTRON | XRAY [TOF | QUASILAUE]`: neutron defaults and guards.
  Anomalous is off and not switched on automatically, `SCALES BATCH` is the
  default, radiation-damage wording becomes stability wording, the anomalous
  signal warning is reworded, and outlier rejections are reported against 2θ.
  Every change is printed in the log.
- `LORENTZ [<p>]`: Lorentz correction `sin²θ/λᵖ` applied on input. Off unless
  asked for.
- Output of the wavelength normalisation: a table and ASCII plot in the log, a
  block in XMLOUT, and a gnuplot script `LAMBDANORM.plt`. The GP version also
  has a 1σ band and the binned training data.
- gnuplot copies (`.plt`) of `NORMPLOT`, `ANOMPLOT`, `CORRELPLOT` and
  `ROGUEPLOT`, switched by `PLOT [NO]GNUPLOT`.
- Documentation in `lawless.md`.

### Changed
- The secondary-beam direction is computed from each observation's own
  wavelength instead of the batch wavelength. This matters for `SECONDARY` and
  `ABSORPTION` on Laue data.
- The unmerged output file carries a `LAMBDA` column when the input had one.

[Unreleased]: https://github.com/aaronfinke/lawless/compare/v0.1.8...HEAD
[0.1.8]: https://github.com/aaronfinke/lawless/compare/v0.1.7...v0.1.8
[0.1.7]: https://github.com/aaronfinke/lawless/compare/v0.1.6...v0.1.7
[0.1.6]: https://github.com/aaronfinke/lawless/compare/v0.1.5...v0.1.6
[0.1.5]: https://github.com/aaronfinke/lawless/compare/v0.1.4...v0.1.5
[0.1.4]: https://github.com/aaronfinke/lawless/compare/v0.1.3...v0.1.4
[0.1.3]: https://github.com/aaronfinke/lawless/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/aaronfinke/lawless/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/aaronfinke/lawless/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/aaronfinke/lawless/releases/tag/v0.1.0
