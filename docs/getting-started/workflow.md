# Scaling Laue data

## Overview

1. **Integrate**, applying any absorption correction at that stage. If the
   integration program applied the Lorentz factor, nothing more is needed; if
   it did not, give lawless the [`LORENTZ`](../guide/lorentz.md) keyword.
   Check which: the programs differ, and applying it twice is as wrong as not
   applying it at all.
2. **Sort and set the symmetry**, with POINTLESS (supplying `LAUEGROUP` and
   `CHOOSE SPACEGROUP` explicitly) or gemmi. Check that the wavelength column
   survives into the sorted file. See
   [Preparing the input file](input-files.md).
3. **Scale with lawless** (below).
4. **Check the normalisation curve** in `LAMBDANORM.plt` before believing the
   statistics. A curve with structure finer than the physics can justify
   usually means too many GP training bins.
5. **Check χ²** by resolution and intensity, and the analyses against batch.
   See [Error model](../guide/error-model.md).

## A starting point for neutron time-of-flight data

```
PROBE NEUTRON
RUN 1 BATCH 1 TO 11
SCALES BATCH BFACTOR ON SECONDARY 0
LAUE NORMGPR 2.10 3.90
LAUE NORMLAMREF 3.00
SDCORRECTION NOREFINE 1.0 0.0 0.0
REJECT 4
OUTPUT MERGED UNMERGED
```

Add [`LORENTZ`](../guide/lorentz.md) only if the integration program did not
apply the Lorentz factor: `LORENTZ` alone for the geometric factor
(\(p = 0\)), or `LORENTZ 4` for the time-of-flight convention (\(p = 4\)).
The MaNDi pipeline does apply it, so this deck omits it.

## A Chebyshev normalisation with two ranges

```
LAUE NORMCHEBYSHEV 6 0.780 1.500
LAUE NORMCHEBYSHEV 6 1.500 6.300
LAUE NORMLAMREF 1.0
SCALES CONSTANT BFACTOR OFF
ANOMALOUS OFF
SDCORRECTION NOREFINE
```

Two ranges handle a discontinuity in the spectrum at the boundary between them.

## Wavelength normalisation only

```
LAMBDAONLY
LAUE NORMGPR 0.780 6.300
LAUE NORMLAMREF 1.0
OUTPUT UNMERGED
```

This fits and applies the wavelength normalisation and nothing else: no other
scales, no outlier rejection. `SCALEUSED` in the unmerged output is then purely
the wavelength scale. See [`LAMBDAONLY`](../keywords/laue.md#lambdaonly).

## What lawless does

With a `LAUE` keyword, the scaling runs in these stages:

```mermaid
flowchart TD
    A[Initial scaling] --> B[Wavelength pre-normalisation]
    B --> C["First-round scaling<br/>(constant scales, no secondary)"]
    C --> D[Outlier rejection]
    D --> E["Main scaling<br/>(full model)"]
    E --> F[Merge and output]
```

**Why the wavelength pass comes first.** The per-batch primary scale and the
wavelength scale are strongly correlated for Laue data, since every batch sees
the whole spectrum. Fitting the wavelength curve first decorrelates them and
gives the joint refinement good starting values.

- With **Chebyshev** normalisation the pre-pass refines only the Chebyshev
  coefficients, for 5 cycles. They are then refined jointly with everything
  else in the main scaling.
- With **GP** normalisation the curve is fitted in the pre-pass directly from
  the data and then held fixed. It has no parameters in the refinement.

With `LAMBDAONLY`, the workflow collapses to the wavelength pass (for the full
`REFINE CYCLES` with Chebyshev), then applying the wavelength scales and
writing the output.
