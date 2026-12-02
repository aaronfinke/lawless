# Comparing runs

Merging statistics from different programs are not comparable, and neither are
runs of the same program with different error-model treatment or different
outlier rejection: each run reports statistics on its own set of surviving
observations, with its own σ. To compare anything with anything:

1. scale each candidate however it wants, writing unmerged output
   (`OUTPUT UNMERGED`);
2. re-merge **every** candidate's unmerged output through one identical pass —
   `ONLYMERGE` at a fixed `RESOLUTION` — and read the statistics from that.

For example:

```
ONLYMERGE
RESOLUTION 40 1.8
SDCORRECTION NOREFINE 1 0 0
REJECT NONE
```

For another program, get *its* unmerged output and put it through the same
pass. SCALA will write one with `OUTPUT AVERAGE UNMERGED`.

If rejection differs between candidates, restrict them all to the observations
common to every candidate before re-merging.

## Three traps

Each of these produced a wrong conclusion before it was caught.

**Mean(I)/sd(I) only compares between runs with the same SD treatment.** It
does not rescale with χ². The same data gave 12.4 at χ² 1.78 unrefined and 4.0
at χ² 0.89 refined — "corrected" values of 9.3 and 4.2, which should agree and
do not. `SdB` and `SdAdd` depend on intensity, so refinement changes the
*shape* of the error model, not just its scale. Compare on R-pim and CC½.

**Do not chase χ² = 1.** On LADI-III data it could not be reached by any SD
setting (`REFINE`, `FIXSDB` and `TIE SDB` all give 0.70; `SdB` and `SdFac` are
degenerate), and loosening `REJECT` to get there collapsed CC½ from 0.889 to
0.627. A χ² below 1 is the expected signature of 4σ rejection truncating the
deviation distribution at low multiplicity.

**Overall R-merge is not comparable between files on different Lorentz
scales.** A Lorentz factor is a monomial in λ and d, so it cancels within a
reflection and leaves the per-shell statistics alone — but it re-weights the
shells, and so moves the overall figure. Applying \(\sin^2\theta\) to LADI-III
data moved overall R-merge from 0.109 to 0.135 while every shell stayed put.
Compare shell by shell. See [Lorentz correction](lorentz.md).

## Completeness is not information

On LADI-III data, keeping all the weak observations added 2 818 unique
reflections whose **median merged I/σ was −0.20**. Completeness went up;
information did not. Check the merged I/σ of whatever a change adds.

## R-factors reward overfitting

A wavelength normalisation that follows noise gives a *lower* R-merge, because
R-factors reward a curve that absorbs random variation. Judge a normalisation
on CC½, on χ² against wavelength, and on whether it reproduces on independent
data — not on R-merge. See
[Why these choices](wavelength-normalisation.md#why-these-choices).
