# The scale model

For each observation \(I_{hl}\) of reflection \(h\), lawless determines an
inverse scale factor \(g_{hl}\) so that \(I_{hl}/g_{hl}\) is on a common scale.
It is a product of terms:

\[
g = g_\mathrm{primary}(\text{batch or }\varphi)
    \times g_B(\text{batch}, 1/d^2)
    \times g_\mathrm{secondary}(\hat{s}_2)
    \times g_\mathrm{detector}(x, y)
    \times w(\lambda)
\]

| term | keyword | description |
|---|---|---|
| \(g_\mathrm{primary}\) | `SCALES BATCH \| ROTATION \| CONSTANT` | scale per batch, smoothed along rotation, or one per run |
| \(g_B\) | `SCALES BFACTOR ON` | relative B-factor, \(\exp(2Bs)\) with \(s = (\sin\theta/\lambda)^2\) |
| \(g_\mathrm{secondary}\) | `SCALES SECONDARY \| ABSORPTION` | spherical-harmonic surface in the direction of the secondary beam (absorption) |
| \(g_\mathrm{detector}\) | `SCALES TILE` | correction for tiled CCD detectors |
| \(w(\lambda)\) | `LAUE` | **wavelength normalisation** (Laue only) |

The first four are inherited from aimless and are described in
[Scaling algorithm](../reference/scaling-algorithm.md). \(w(\lambda)\) is
described in [Wavelength normalisation](wavelength-normalisation.md). Without
a `LAUE` keyword, \(w(\lambda) = 1\) and lawless behaves exactly as aimless.

The scales are refined by minimising

\[
\sum_{h}\sum_{l} w_{hl}\left(I_{hl} - g_{hl}\,\langle I_h\rangle\right)^2
\]

where \(\langle I_h\rangle\) is the current best estimate of the true
intensity. See [Scaling algorithm](../reference/scaling-algorithm.md).

## The Lorentz correction is not part of g

When requested with [`LORENTZ`](lorentz.md), the Lorentz correction is applied
to the intensities and their standard deviations as the file is read, before
any scaling, and it is not refined. It does not appear in `SCALEUSED`.

## Laue geometry and the secondary beam

The secondary beam direction is \(\hat{s}_\mathrm{out} = \hat{s}_\mathrm{in} +
\lambda\mathbf{q}\), so the wavelength sets the scattering angle. For Laue data
lawless uses each observation's own wavelength here; using the batch
wavelength would misdirect the secondary beam by a median of 6.4° (up to 18°)
over a 2.1–3.9 Å band. Monochromatic data are unaffected.
