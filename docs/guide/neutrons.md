# Neutron data

```
PROBE  NEUTRON | XRAY            (default XRAY)
PROBE  NEUTRON TOF | QUASILAUE   (default TOF)
```

`PROBE` names the radiation and, for neutrons, the instrument class. It changes
**defaults, guards and reporting only**. It never applies a correction that
cannot be seen in the log or overridden by another keyword, everything it
switches stays independently settable, and the log prints a block naming every
default it changed. With `PROBE XRAY` (the default) the output is identical to
the same build without the keyword.

The second word describes the **instrument**, not the radiation:

- **`TOF`** (time-of-flight, e.g. MaNDi at SNS) separates diffraction orders in
  time, so there are no harmonics to deconvolute.
- **`QUASILAUE`** (a reactor instrument, e.g. LADI-III at ILL) does not
  separate them, and would need harmonic deconvolution, which lawless does not
  implement. lawless warns about this.

## What `PROBE NEUTRON` changes

| change | why | override |
|---|---|---|
| `ANOMALOUS` is off, and is **not** switched on automatically | Neutron scattering lengths have no imaginary component except for a few isotopes with a nuclear resonance near thermal energies (¹¹³Cd, ¹⁵⁷Gd, ¹⁴⁹Sm, ¹⁵¹Eu, ¹⁰B, ⁶Li, ¹¹³In). Without this, aimless switches anomalous on by itself whenever it thinks it sees a signal. | `ANOMALOUS ON` |
| the polarisation factor is set to zero | There is no polarisation factor for neutrons (\(f_P = 1\)). | — |
| `SCALES BATCH` becomes the default | Laue exposures are stationary, so φ is not a scaling variable and rotation smoothing has nothing to smooth over. A run with only one batch gets one scale and B for the run, as `SCALES CONSTANT`. | any explicit `BATCH`, `ROTATION`, `SPACING`, `BROTATION` or `CONSTANT` |
| radiation-damage wording becomes stability wording | Neutrons do not damage the crystal as X-rays do. The relative B-factor is not a dose correction; it is a relative resolution-dependent scale absorbing crystal slippage, centring and changes in illuminated volume. | — |
| outlier rejections are also reported against 2θ | `REJECT` tests against a weighted mean whose weights vary with wavelength and resolution, so for Laue data the rejection rate is a function of scattering angle. The table makes that visible. | — |
| the "significant anomalous signal" warning is reworded | It is almost never anomalous scattering. See below. | — |

## Friedel differences are a wavelength diagnostic

For everything but the resonant isotopes listed above, the imaginary part of
the scattering length is negligible and essentially flat across a thermal
band. So when lawless reports "a significant anomalous signal" on neutron data,
it is reporting something real about the *data* and mislabelling its cause.
Under `PROBE NEUTRON` the message is reworded rather than suppressed: it says
the difference is real, that it is unlikely to be anomalous scattering, and
that it should be read as a scaling diagnostic.

**Why this matters for Laue data.** In a stationary Laue exposure, \(h\) and
\(-h\) essentially never both diffract. So in a non-centrosymmetric space group
Friedel mates come from **different exposures**, each at **its own
wavelength**. That stacks three independent error sources onto one statistic:

1. the wavelength normalisation, evaluated at two different wavelengths;
2. absorption, along two different paths through the crystal;
3. scale and B-factor errors between exposures.

This inverts the X-ray rotation case, where Friedel mates are usually recorded
at the same wavelength minutes apart and a false anomalous signal points
almost exclusively at absorption. **For neutron Laue data the wavelength curve
is the first suspect.** A neutron dataset showing "anomalous signal", with no
resonant isotope present, is telling you the λ curve is wrong.

`ANOMALOUS OFF` merges I+ and I−, so the merged data hide the discrepancy, but
the analysis still runs and still reports it.

## Instruments lawless has been run on

| instrument | geometry | `PROBE` |
|---|---|---|
| MaNDi, SNS | time-of-flight Laue, stationary exposures, spherical array of Anger cameras; 2.1–3.9 Å band | `NEUTRON TOF` |
| LADI-III, ILL | reactor quasi-Laue, rotating crystal, cylindrical image plate; 2.8–3.8 Å band | `NEUTRON QUASILAUE` |
| PCS, LANSCE (now defunct) | time-of-flight Laue, two-chopper system; 0.72–6.30 Å band | `NEUTRON TOF` |
| BioCARS, APS | pink-beam X-ray Laue; 0.95–1.30 Å band | `XRAY` (default) |
| BioMAX, MAX IV | monochromatic X-ray rotation; 0.729 Å | `XRAY` (default) |

The BioMAX data are monochromatic. They are a regression test: lawless and
AIMLESS give merged intensities on them that agree to within 1.5×10⁻⁵ σ.

LADI-III is the useful counterpart to MaNDi: the crystal rotates between
exposures, so the laboratory and crystal frames genuinely decouple, which
stationary MaNDi exposures never do. That makes it the right kind of dataset
for anything involving `SECONDARY` or orientation.

## Checks on Laue input

These are triggered by `LAUE`, not by `PROBE`: monochromatic neutron data are
perfectly scalable and must not trip them.

- **No wavelength column with a `LAUE` keyword is a fatal error.** Left to run,
  the GP would complete and hand back badly scaled data (R-merge 0.316 against
  0.223 on one test set), and the Chebyshev fit would abort much later.
- Batches whose `LDTYPE` is not 3 (Laue) give a warning; the header may simply
  be unset.
