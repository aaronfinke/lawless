# Input and output files

## Input

### HKLIN

An unmerged MTZ file sorted on `H K L M/ISYM BATCH`, for example from
POINTLESS. See [Preparing the input file](../getting-started/input-files.md).

**Compulsory columns**

| column | |
|---|---|
| `H K L` | indices |
| `M/ISYM` | partial flag and symmetry number |
| `BATCH` | batch number |
| `I` | intensity (summation-integrated) |
| `SIGI` | σ(I) |

**Optional columns**

| column | |
|---|---|
| `LAMBDA`, `LAM` or `WAVELENGTH` | **lawless.** Wavelength of each observation, in Å, matched without regard to case; the first present in that order is used. **Required with `LAUE`.** |
| `XDET YDET` | position on the detector, in any units, with the range given in each batch header |
| `ROT` | rotation angle φ. Without it, only `SCALES BATCH` is valid, and the batch number is used as φ in the secondary-beam geometry. |
| `IPR`, `SIGIPR` | profile-fitted intensity and its σ |
| `SCALE`, `SIGSCALE` | previously calculated scale factor, applied on input |
| `TIME` | time, for B-factor variation (`ROT` is used if absent) |
| `MPART` | partial flag from Mosflm |
| `FRACTIONCALC` | calculated fraction, needed to scale partials |
| `LP` | Lorentz–polarisation correction (already applied) |
| `FLAG` | error flags from Mosflm (see below) |
| `BGPKRATIOS` | packed background and peak ratios and background gradient, from Mosflm, to go with `FLAG` |
| `LATTNUM` | lattice number, for multi-lattice data |
| `Hn Kn Ln` | indices of overlapped observations, for multi-lattice data |

By default, observations with a non-zero `FLAG` are omitted. They may be
accepted with [`KEEP`](../keywords/files.md#keep). The bits are:

| bit | meaning |
|---|---|
| 1 | `BGRATIO` too large |
| 2 | `PKRATIO` too large |
| 4 | negative by more than 5σ |
| 8 | background gradient too high |
| 16 | profile-fitted overload |
| 32 | profile-fitted "edge" reflection |

### HKLREF and XYZIN

A reference file for analysis of agreement by batch, or for scaling to a
reference: intensities or amplitudes (squared). Alternatively, coordinates
(`XYZIN`) from which intensities are calculated, for analysis only. See
[`HKLREF`](../keywords/files.md#hklref-and-labref).

## Output reflection files

Separate files are written for each dataset, named from HKLOUT with
`_<dataset>` appended.

### HKLOUT (merged)

`OUTPUT [MTZ] MERGED`. Columns:

```
H K L IMEAN SIGIMEAN I(+) SIGI(+) I(-) SIGI(-)
```

There are no `M/ISYM` or `BATCH` columns. `I(+)` and `I(-)` are the means of the
Bijvoet positive and negative reflections, and are present even with
`ANOMALOUS OFF`.

### HKLOUTUNMERGED

`OUTPUT [MTZ] UNMERGED [REDUCED | ORIGINAL]`. Unmerged data with scales
applied, partials summed or scaled (unmatched partials removed), and outliers
rejected. One intensity is written, chosen by `INTENSITIES`. Without
`HKLOUTUNMERGED` or `UNMERGEDOUT`, the name is HKLOUT with `_unmerged`
appended.

| column | |
|---|---|
| `H K L` | reduced or original indices (see [`OUTPUT`](../keywords/files.md#output)) |
| `M/ISYM` | symmetry number |
| `BATCH` | as input |
| `I SIGI` | **scaled** intensity and σ |
| `SCALEUSED` | scale factor applied, \(1/g\): \(I_\mathrm{out} = I_\mathrm{in}\times\mathrm{SCALEUSED}\). Do not apply it again. |
| `SIGSCALEUSED` | σ of the scale applied |
| `NPART` | number of parts: 1 for fulls, negative for scaled partials (−1 for a scaled single-part partial) |
| `FRACTIONCALC` | total fraction, if in the input |
| `TIME`, `XDET YDET`, `WIDTH`, `LP` | copied from input if present |
| `ROT` | copied from input if present (averaged over the parts of a partial) |
| `LAMBDA` | **lawless.** Wavelength, written whenever the input had a wavelength column, under the name `LAMBDA` whatever its input label |

### SCALEPACK, SCALEPACKUNMERGED

`OUTPUT SCALEPACK MERGED` and `OUTPUT SCALEPACK UNMERGED`. Without explicit
names, `SCALEPACK` is HKLOUT with extension `.sca`, and `SCALEPACKUNMERGED` is
`SCALEPACK` with `_unmerged` appended.

## Other output files

| file | content |
|---|---|
| `XMLOUT` | XML for plotting and pipelines: the plot data below, all `$TABLE` graphs, and the wavelength normalisation |
| `SCALES` | scale factors from `DUMP`, for `RESTORE` |
| `ROGUES` | list of bad agreements |
| `TILEIMAGE` | detector image of the CCD tile correction, if active, in ADSC format (view with adxv) |
| `LAMBDANORM.plt` | **lawless.** gnuplot script of the wavelength normalisation curve (Laue only). The GP version has a 1σ band and the training bins. |

These are also represented in XMLOUT, and written both in xmgrace format
(readable by loggraph) and, by lawless, as gnuplot scripts with extension
`.plt`:

| file | content |
|---|---|
| `NORMPLOT` | normal probability plot from the merge stage |
| `ANOMPLOT` | normal probability plot of anomalous differences \((I^+ - I^-)/\sqrt{\sigma(I^+)^2 + \sigma(I^-)^2}\) |
| `CORRELPLOT` | scatter plot of pairs of anomalous differences (in multiples of rms) from random half-datasets, one per output dataset |
| `ROGUEPLOT` | positions on the detector (an ideal virtual detector with the rotation axis horizontal) of rejected outliers, with the main ice rings |

Open a `.plt` file with `gnuplot -p <file>`. See
[`PLOT`](../keywords/files.md#plot).
