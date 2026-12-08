# Running the program

```
lawless HKLIN foo_in.mtz HKLOUT foo_out.mtz [XMLOUT foo.xml] <<EOF
...keywords...
EOF
```

lawless reads keywords from standard input. The reflection files and the XML
file may be assigned on the command line, and some of them (marked \*) may
also be given as keywords.

**Input files**
:   `HKLIN`\*, `HKLREF`\*, `XYZIN`\*

**Output files**
:   `HKLOUT`\*, `XMLOUT`\*

The other output files have fixed names in the working directory. Naming one
on the command line (`ROGUES myrogues`, say) is accepted but has no effect.
Each can be renamed by an environment variable of the same name, and two of
them by a keyword:

**Other output files**
:   `SCALES` (keyword [`DUMP`](../keywords/scaling.md#dump-and-restore)),
    `ROGUES` (keyword [`ROGUES`](../keywords/files.md#rogues)), `TILEIMAGE`

**Plot files, also represented in XMLOUT**
:   `ROGUEPLOT`, `NORMPLOT`, `ANOMPLOT`, `CORRELPLOT`, and their gnuplot
    copies with the extension `.plt`; `LAMBDANORM.plt` for Laue data.

```
SCALES=run1.scales NORMPLOT=run1.normplot lawless HKLIN in.mtz HKLOUT out.mtz < deck
```

**Optional output reflection files**, otherwise named from `HKLOUT`
:   `HKLOUTUNMERGED`, `SCALEPACK`, `SCALEPACKUNMERGED`

The option `--no-input` makes the program run immediately with default options,
using the file assignments from the command line, without waiting for keyword
input.

The program is called `lawless`; each build also makes a symlink `aimless`
to it in the build directory, for scripts that expect that name.

!!! note "Each keyword on one line"
    The keyword reader does not join lines ending in `-`. Write each keyword
    and all its sub-keywords on a single line.

## Choosing a scaling model

The best form of the scaling depends a great deal on how the data were
collected. For monochromatic rotation data, the usual recommendation (and the
default) is

```
SCALES ROTATION SPACING 5 SECONDARY BFACTOR ON BROTATION SPACING 20
```

For **Laue** data the exposures are stationary, so the rotation angle is not a
useful scaling variable. Use `SCALES BATCH` (one scale per exposure; the
default under `PROBE NEUTRON`) or `SCALES CONSTANT` (one per run), and add the
wavelength normalisation with `LAUE`. See
[Scaling Laue data](workflow.md).

Some general hints, from the aimless documentation:

1. Only use `SCALES BATCH` if every image is different from every other one:
   off-line detectors (including film), rapidly or discontinuously changing
   incident flux, serial data (XFEL), or stationary Laue exposures. It may be
   very slow with many batches.
2. If there is a discontinuity between one set of images and another (a change
   of exposure time, for example), flag them as different runs. This is done
   automatically if no runs are specified.
3. The `SECONDARY` correction provides a correction for absorption, and is the
   default for rotation data. It should always be restrained with
   `TIE SURFACE` (the default). `ABSORPTION` (crystal frame) is similar to
   `SECONDARY` (camera frame) in most cases, but may be preferable if data were
   collected from several alignments of the same crystal. Both need a valid
   orientation in the batch headers; see
   [Preparing the input file](input-files.md#orientation-for-absorption-corrections).
4. Use a B-factor correction unless the data are only very low resolution. For
   X-rays the relative B-factor is traditionally a correction for radiation
   damage; for neutrons it absorbs crystal slippage, centring and changes in
   illuminated volume.
5. When trying a more complex model, scale with a simple one first, to check
   that the elaborate model gives a real improvement.
6. Multiple MAD datasets should be scaled together in one pass, outliers
   rejected across all datasets, and each wavelength merged separately. This is
   the default if multiple datasets are present.

## Control of flow

`ONLYMERGE` skips the scaling (often with `RESTORE` to read in previously
determined scales), calculates statistics and writes the data.

`LAMBDAONLY` fits and applies only the wavelength normalisation.

## Datasets

Multiple datasets (for example several wavelengths of a MAD experiment, or
several crystals) are defined in POINTLESS. By default they are scaled
together, with outliers rejected across all datasets, and merged into separate
output files. See [`REJECT`](../keywords/scaling.md#reject) (`COMBINE` and
`SEPARATE`), [`OUTPUT`](../keywords/files.md#output) and
[`NAME`](../keywords/files.md#name).
