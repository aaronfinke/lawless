# Output

## Reflection files

| file | content | keyword |
|---|---|---|
| `HKLOUT` | merged intensities, one file per dataset | `OUTPUT MERGED` (default) |
| `HKLOUTUNMERGED` | scaled, unmerged observations | `OUTPUT UNMERGED` |
| `SCALEPACK`, `SCALEPACKUNMERGED` | the same in Scalepack format | `OUTPUT SCALEPACK` |

See [`OUTPUT`](../keywords/files.md#output) and
[Files](../reference/files.md) for the columns.

### The unmerged file

The unmerged file holds the **scaled** intensities, not the raw ones:

\[
I_\mathrm{out} = I_\mathrm{in} \times \mathrm{SCALEUSED},
\qquad \mathrm{SCALEUSED} = 1/g
\]

`SCALEUSED` records the factor that **was applied**, not one still to apply.

!!! warning
    Do not divide by `SCALEUSED` again before computing merging statistics.
    Doing so roughly doubles R-merge.

`SCALEUSED` holds the scale only. A [Lorentz correction](lorentz.md) applied on
input is already in both `I_in` and `I_out`.

When the input had a wavelength column, the unmerged output carries it as
`LAMBDA`, so scaled Laue data can be rescaled or analysed against wavelength
without going back to the input file. Under `LAMBDAONLY`, `SCALEUSED` is purely
the wavelength scale \(w(\lambda)\).

## Log and XML

The log file contains all the usual aimless analyses — against batch, against
resolution and intensity, completeness, anomalous signal — plus, for Laue data:

- the wavelength normalisation curve, as a table and ASCII plot
  ([details](wavelength-normalisation.md#output));
- for the GP, a one-line summary of each fit pass and the σ²-vs-I slope
  \(b(\lambda)\) table used for `NORMGPRWEIGHT EXPECTED`;
- with `SDLAMBDA`, the fitted wavelength exponent per run;
- under `PROBE NEUTRON`, a block listing every default `PROBE` changed, and the
  outlier rejections against 2θ.

`XMLOUT` holds the same information in machine-readable form, including the
`<WavelengthNormalisation>` or `<WavelengthNormalisationGPR>` block.

## Plot files

| file | content |
|---|---|
| `LAMBDANORM.plt` | wavelength normalisation curve (gnuplot) — Laue only |
| `NORMPLOT`, `NORMPLOT.plt` | normal probability plot of deviations |
| `ANOMPLOT`, `ANOMPLOT.plt` | normal probability plot of anomalous differences |
| `CORRELPLOT`, `CORRELPLOT.plt` | anomalous difference scatter plot |
| `ROGUEPLOT`, `ROGUEPLOT.plt` | rejected outliers on the detector |

The extensionless files are the inherited xmgrace/loggraph format. The `.plt`
files are self-contained gnuplot (5.0 or newer) scripts with the data inline:

```bash
gnuplot -p LAMBDANORM.plt
```

`PLOT NOGNUPLOT` suppresses the `.plt` files (including `LAMBDANORM.plt`);
`PLOT NOXMGR` suppresses the xmgrace files. The two are independent. See
[`PLOT`](../keywords/files.md#plot).

## Other files

| file | content |
|---|---|
| `SCALES` | refined scale parameters, for `RESTORE` |
| `ROGUES` | list of rejected outliers and large deviations |
| `TILEIMAGE` | detector tile correction image, with `SCALES TILE` |
