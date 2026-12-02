# Preparing the input file

lawless reads the same input as aimless: an **unmerged multi-record MTZ file,
sorted on `H K L M/ISYM BATCH`**. For Laue data there are some extra
requirements, and integration programs from outside CCP4 routinely miss some of
them.

## The wavelength column

**A per-observation wavelength column is mandatory whenever the `LAUE` keyword
is given.** It may be labelled `LAMBDA`, `LAM` or `WAVELENGTH`, matched without
regard to case. If more than one is present, the first in that order is used
and the others are ignored: a file carrying both `Lambda` and `wavelength` uses
`Lambda`. The label actually found is reported in the log:

```
Per-reflection wavelength taken from column Lambda
```

If `LAUE` is given and there is no wavelength column, lawless stops. Without
one every observation in a batch would share the batch-header wavelength, and
the normalisation would have nothing to fit.

## Sorting the file

### With POINTLESS

The usual route is to run the unmerged data through
[POINTLESS](https://www.ccp4.ac.uk/html/pointless.html).

!!! warning "Use POINTLESS newer than 1.13.6"
    POINTLESS 1.13.6, shipped with CCP4 9, does not pass the wavelength column
    through to its output (nor any other column it does not itself use), and
    lawless then refuses to run any `LAUE` normalisation. POINTLESS 1.16.1
    keeps it, and says `Additional unrecognised columns passed unchanged to
    output file`. Check that the wavelength column survives into the sorted
    file.

POINTLESS cannot reliably determine the Laue group from *unnormalised* Laue
data: the wavelength dependence inflates the disagreement between symmetry
mates, so the identity operation itself scores poorly and the ranking is
unreliable. Give the answer explicitly:

```
LAUEGROUP P 6/m m m
CHOOSE SPACEGROUP P 65 2 2
```

### With gemmi

If you already know the space group, a file can be sorted with
[gemmi](https://gemmi.readthedocs.io/) instead. This keeps every column,
including the wavelength:

```python
import gemmi

mtz = gemmi.read_mtz_file("unmerged.mtz")
mtz.switch_to_original_hkl()   # undo any existing reduction, using M/ISYM
mtz.switch_to_asu_hkl()        # reduce to the CCP4 asymmetric unit, setting M/ISYM
mtz.sort(5)                    # sort on the first five columns: H K L M/ISYM BATCH
mtz.write_to_file("sorted.mtz")
```

This uses the space group already in the file and does no symmetry
determination. The file must have `H K L M/ISYM BATCH` as its first five
columns. If it has no `M/ISYM` column, add one set to 1 (original indices)
before running this. On the test data the result is identical, row for row, to
POINTLESS run with `SPACEGROUP HKLIN`.

## What the MTZ file must contain

Three separate failures have been seen feeding Laue files from outside CCP4 to
POINTLESS and lawless, none of which gives an obvious error:

| missing | symptom |
|---|---|
| `M/ISYM` column | POINTLESS reads the file as **merged**, collapses it (122 779 observations to 22 213 in one case) and silently drops the extra columns. `M/ISYM` is what marks a file as unmerged; `BATCH` alone is not enough. Write it as 1 throughout for unreduced indices. |
| batch headers | POINTLESS reports one batch regardless of the `BATCH` column. Batch records must exist, with `LDTYPE = 3`, a cell, and a non-zero `PHIRANGE`. |
| `HKL_base` dataset | Some writers (reciprocalspaceship, for example) put every column into dataset 0 with no base dataset, and POINTLESS dies with `Dataset::pxdname, setid not found`. Base columns belong in dataset 0, data in dataset ≥ 1, and each batch's `LBSETID` must point at the latter. |

## Batch headers

| field | needed for | if absent |
|---|---|---|
| `LDTYPE = 3` | marks the data as Laue | warning only |
| `UMAT` (orientation) | `SCALES SECONDARY` / `ABSORPTION` | the correction refines flat and does nothing — no warning is given |
| `ROT` column | per-batch φ | the batch number is substituted for φ |

### Orientation, for absorption corrections

The secondary-beam and absorption corrections need a valid crystal orientation
for every batch. lawless rejects orientation data if \(\det(U) \le 0.9\) or
\(U = I\), and then refuses `SECONDARY` and `ABSORPTION`. To supply it:

- `UMAT` is stored **column-major**, and must satisfy \(U B = UB\) with \(B\)
  built from the **symmetry-constrained** cell. POINTLESS constrains batch cells
  on output, so a \(U\) paired with an unconstrained cell will not survive.
- `SOURCE` is **anti-parallel to the beam**, and `E1` is the principal rotation
  axis. The laboratory frame is built from those two, so the header frame need
  not be canonical: it only has to be self-consistent and name the beam and the
  axis correctly.
- **A `ROT` column is mandatory.** With no `ROT` column the batch number is
  used as φ, and the source vector is back-rotated by hundreds of degrees. For
  stills, whose exposure-to-exposure rotation is carried in `U` and `SOURCE`,
  write `ROT = 0`.
- **A batch φ range is not needed** for the secondary-beam geometry. A zero
  range (stills) does not disable `SECONDARY`; it only disables
  rotation-smoothed primary scales.

For Laue data the secondary beam direction is computed from each observation's
own wavelength, not the batch wavelength. (Using the batch wavelength would
misdirect it by a median of 6° over a 2.1–3.9 Å band.)

## Lorentz correction

Find out whether your integration program applied the Lorentz factor. If it did
not, give lawless the [`LORENTZ`](../guide/lorentz.md) keyword. Programs differ,
and applying it twice is as wrong as not applying it at all.
