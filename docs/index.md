# lawless

**Scale and merge Laue and neutron diffraction data, with wavelength normalisation.**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23929955.svg)](https://doi.org/10.5281/zenodo.23929955)

lawless is the Laue branch of CCP4 [aimless](https://www.ccp4.ac.uk/html/aimless.html).
It keeps everything aimless does — scaling, outlier rejection, error-model
correction, merging and the full set of data-quality statistics — and adds what
Laue data, and neutron Laue data in particular, need:

<div class="grid cards" markdown>

-   :material-sine-wave: **Wavelength normalisation**

    ---

    A term \(w(\lambda)\) in the scale model for the incident spectrum and the
    wavelength response of the detector, fitted as a Chebyshev polynomial or as
    a Gaussian process.

    [:octicons-arrow-right-24: Wavelength normalisation](guide/wavelength-normalisation.md)

-   :material-atom: **Neutron defaults**

    ---

    `PROBE NEUTRON` switches off anomalous handling, sets batch scaling, and
    rewords the reports that assume X-ray radiation damage.

    [:octicons-arrow-right-24: Neutron data](guide/neutrons.md)

-   :material-angle-acute: **Lorentz correction**

    ---

    `LORENTZ` applies \(\sin^2\theta/\lambda^p\) on input, for data whose
    integration program did not.

    [:octicons-arrow-right-24: Lorentz correction](guide/lorentz.md)

-   :material-chart-bell-curve-cumulative: **Wavelength-dependent errors**

    ---

    `SDCORRECTION ... SDLAMBDA` adds a wavelength term to the error model, for
    scatter that varies with \(\lambda\).

    [:octicons-arrow-right-24: Error model](guide/error-model.md)

</div>

Monochromatic data are scaled exactly as by aimless: without the `LAUE`
keyword there is no wavelength term and the program behaves identically.
lawless is intended as a replacement for **LSCALE** and **LAUENORM** from the
Daresbury Laue suite, and for SCALA, the predecessor of aimless.

## Quick look

```
lawless HKLIN sorted.mtz HKLOUT scaled.mtz <<EOF
PROBE NEUTRON
LAUE NORMGPR 2.10 3.90
LAUE NORMLAMREF 3.00
OUTPUT MERGED UNMERGED
EOF
```

The input is an unmerged MTZ sorted on `H K L M/ISYM BATCH`, with a wavelength
for every observation. See [Preparing the input file](getting-started/input-files.md)
and [Scaling Laue data](getting-started/workflow.md).

## How it differs from aimless

| | aimless | lawless |
|---|---|---|
| wavelength | one per batch (`ALAMBD` in the batch header) | one per observation (`LAMBDA` / `LAM` / `WAVELENGTH` column) |
| scale model | primary × B-factor × secondary × detector | … × wavelength normalisation |
| error model | \(\mathrm{SdFac}\sqrt{\sigma^2 + \mathrm{SdB}\,I + (\mathrm{SdAdd}\,I)^2}\) | optional wavelength term on top |
| radiation | X-ray assumed throughout | `PROBE NEUTRON` changes defaults, guards and reporting |
| Lorentz | assumed already applied | optional `LORENTZ` correction on input |
| output | unmerged MTZ | unmerged MTZ carries `LAMBDA`; gnuplot `.plt` plot files, including `LAMBDANORM.plt` |

## Keywords unique to lawless

| keyword | what it does |
|---|---|
| [`LAUE NORMCHEBYSHEV`](keywords/laue.md#laue) | wavelength normalisation as a refined Chebyshev polynomial, up to 5 ranges |
| [`LAUE NORMGPR`](keywords/laue.md#laue) | wavelength normalisation as a Gaussian process, fitted once and held fixed |
| [`LAUE NORMLAMREF`](keywords/laue.md#laue) | wavelength at which \(w(\lambda) = 1\) |
| [`LAMBDAONLY`](keywords/laue.md#lambdaonly) | apply the wavelength normalisation and nothing else |
| [`SDCORRECTION ... SDLAMBDA`](keywords/laue.md#sdcorrection-sdlambda) | wavelength term \((\lambda/\lambda_\mathrm{ref})^{\mathrm{SdLam}}\) in the SD correction |
| [`PROBE`](keywords/laue.md#probe) | neutron defaults and reporting |
| [`LORENTZ`](keywords/laue.md#lorentz) | Lorentz correction \(\sin^2\theta/\lambda^p\) on input |
| [`PLOT GNUPLOT`](keywords/files.md#plot) | gnuplot copies of the plot files |

## Authors

lawless is by Phil Evans (MRC Laboratory of Molecular Biology), author of
aimless, and Aaron Finke (European Spallation Source ERIC), who wrote the Laue
extensions. See [Citing and licence](about/citing.md).
