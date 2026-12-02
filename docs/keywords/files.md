# Files and output keywords

## HKLIN, HKLOUT, XMLOUT

```
HKLIN  <input file>
HKLOUT <output file>
XMLOUT <XML output file>
```

Filenames, as an alternative to giving them on the command line.

## OUTPUT

```
OUTPUT [MTZ] [NO]MERGED [UNMERGED [SPLIT | TOGETHER]] [SCALEPACK [MERGED | UNMERGED]]
       [ORIGINAL | REDUCED] [NONE]
```

What goes in the output files. Two kinds of file can be written, in MTZ or
Scalepack format:

- **merged** (`MERGED` or `AVERAGE`): the average intensity of each hkl, with
  \(\langle I^+\rangle\) and \(\langle I^-\rangle\);
- **unmerged** (`UNMERGED`): observations not averaged, but with scales applied,
  partials summed or scaled, and outliers rejected.

Up to four files can be written at once. The default is one merged MTZ file
per dataset.

| sub-keyword | meaning |
|---|---|
| `NONE` | no output file |
| `MERGED`, `AVERAGE` | merged intensities [default] |
| `UNMERGED` | unmerged, scaled observations. Named from HKLOUT with `_unmerged` appended, unless `UNMERGEDOUT` gives a name. |
| `SPLIT`, `TOGETHER` | with several datasets, MTZ files are split into one per dataset by default; `UNMERGED TOGETHER` puts all datasets in one unmerged file |
| `REDUCED` | unmerged hkl reduced to the asymmetric unit, with `M/ISYM` to regenerate the original [default] |
| `ORIGINAL` | unmerged hkl as measured, with `ISYM = 1` |
| `SCALEPACK` (or `POLISH`) | write Scalepack format. With `UNMERGED`, it matches Scalepack's "output nomerge original index". |

In `REDUCED` files, for odd `ISYM`, \((\mathrm{ISYM} - 1)/2\) indexes the
symmetry operators in the order stored in the MTZ file; an even `ISYM` marks a
Friedel-related hkl.

The unmerged MTZ carries the scaled intensity and `SCALEUSED`, and `LAMBDA` for
Laue data. See [Output](../guide/output.md#the-unmerged-file) and
[Files](../reference/files.md#output-reflection-files).

## UNMERGEDOUT

```
UNMERGEDOUT <file>
```

Filename for the unmerged MTZ output, when selected with `OUTPUT UNMERGED`.

## NAME

```
NAME PROJECT <project> CRYSTAL <crystal> DATASET <dataset>
```

Assign or reassign the project, crystal and dataset names in the output file.
They supersede those in the input file and redefine the single output dataset;
they apply to all data. `DATASET` must be present and may be given as
`crystal/dataset`. Multiple datasets must be defined in POINTLESS.

## TITLE

```
TITLE <new title>
```

Replace the title, which is otherwise copied from HKLIN to HKLOUT. The title
also appears in the header of the gnuplot files.

## HKLREF and LABREF

```
HKLREF <reference MTZ file>
LABREF [F= | I=]<column label>
```

A reference reflection file, used to compare with the scaled data — R-factors
and correlations against batch, to locate bad regions of data — and for
`REFINE REFERENCE`. See [`REFINE`](scaling.md#refine).

For refinement it should hold merged measured intensities from a reference
crystal (amplitudes are accepted but deprecated, being biased by French–Wilson
treatment). For analysis only, it could hold intensities calculated from the
current model, e.g. `FC_ALL_LS` from Refmac; amplitudes are squared, and
intensities are scaled to the merged data with a scale and an anisotropic
B-factor.

`LABREF` picks the column. Without it the first intensity column (or, failing
that, the first amplitude) is used. σ is taken from the next column. Contiguous
columns need only the first named: `LABREF I=I(+)` picks up `I(+)`, `SIGI(+)`,
`I(-)`, `SIGI(-)`.

## XYZIN

```
XYZIN <coordinate file>
```

A reference coordinate set, for analysis only (not for refinement). Structure
factors are calculated from it and used as `HKLREF` would be. The file must
contain a space group name in full with spaces (`P 21 21 21`) and the cell, as
in a PDB `CRYST1` record.

## ROGUES

```
ROGUES <file>
```

Name for the list of rejected outliers and large deviations [default `ROGUES`].

## PLOT

```
PLOT [NOXMGR | XMGR] [NOGNUPLOT | GNUPLOT]
```

By default the 2D plots `ROGUEPLOT`, `NORMPLOT`, `ANOMPLOT` and `CORRELPLOT`
are written to separate files in the format of xmgrace, which loggraph can also
read. `PLOT NOXMGR` suppresses them (in ccp4i2, for instance, they are not
needed, as XMLOUT holds the same data).

**lawless adds** gnuplot copies of the same plots, with the extension `.plt`
(`ROGUEPLOT.plt` and so on), plus `LAMBDANORM.plt` for Laue data.
`PLOT NOGNUPLOT` suppresses them. The two switches are independent.

## KEEP

```
KEEP [OVERLOADS | BGRATIO <max> | PKRATIO <max> | GRADIENT <max> | EDGE | MISFIT]
```

Accept observations flagged as rejected in the `FLAG` column (from Mosflm).
By default, any observation with a non-zero `FLAG` is rejected. Accepted
flagged observations may be marked in the ROGUES file.

| sub-keyword | accept |
|---|---|
| `OVERLOADS` | profile-fitted overloads |
| `BGRATIO <max>` | observations whose ratio of rms background deviation to that expected from counting statistics is below `max` [Mosflm default 3.0] |
| `PKRATIO <max>` | fully recorded observations with peak-fitting rms/σ below `max` [Mosflm default 3.5] |
| `GRADIENT <max>` | observations with background gradient below `max` [Mosflm default 0.03] |
| `EDGE` | profile-fitted observations on the edge of the active detector area |
| `MISFIT` | reflections flagged as `MISFIT` by XDS (outliers in its CORRECT step) |
