# Keywords

lawless reads keywords from standard input, one per line. Only the first four
characters of a keyword are significant, and case does not matter. Each keyword
with all its sub-keywords must be on a **single line**: lines ending in `-` are
not joined.

## New in lawless

| keyword | purpose |
|---|---|
| [`LAUE`](laue.md#laue) | wavelength normalisation, Chebyshev or Gaussian process |
| [`LAMBDAONLY`](laue.md#lambdaonly) | apply only the wavelength normalisation |
| [`LORENTZ`](laue.md#lorentz) | Lorentz correction on input |
| [`PROBE`](laue.md#probe) | radiation type and instrument class |
| [`SDCORRECTION ... SDLAMBDA`](laue.md#sdcorrection-sdlambda) | wavelength term in the error model |
| [`PLOT [NO]GNUPLOT`](files.md#plot) | gnuplot plot files |

## Scaling and merging

| keyword | purpose |
|---|---|
| [`RUN`](scaling.md#run) | define runs |
| [`SCALES`](scaling.md#scales) | the scaling model |
| [`SDCORRECTION`](scaling.md#sdcorrection) | correction of the standard deviations |
| [`USESDPARAMETER`](scaling.md#usesdparameter) | include scale errors in σ |
| [`PARTIALS`](scaling.md#partials) | treatment of partially recorded reflections |
| [`INITIAL`](scaling.md#initial) | initial scale factors |
| [`INTENSITIES`](scaling.md#intensities) | summation, profile-fitted or combined intensities |
| [`REJECT`](scaling.md#reject) | outlier rejection |
| [`ICERING`](scaling.md#icering) | ice-ring handling |
| [`ANOMALOUS`](scaling.md#anomalous) | separate I+ and I− |
| [`RESOLUTION`](scaling.md#resolution) | resolution limits |
| [`ANALYSIS`](scaling.md#analysis) | analysis parameters |
| [`ONLYMERGE`](scaling.md#onlymerge) | merge only, no scaling |
| [`DUMP`, `RESTORE`](scaling.md#dump-and-restore) | save and read scales |
| [`REFINE`](scaling.md#refine) | refinement cycles, method, threads |
| [`EXCLUDE BATCH`](scaling.md#exclude-batch) | exclude batches |
| [`TIE`](scaling.md#tie) | restraints |
| [`LINK`, `UNLINK`](scaling.md#link-and-unlink) | share surface parameters between runs |
| [`BINS`](scaling.md#bins) | analysis bins |
| [`CELL`](scaling.md#cell) | override the cell |
| [`BFACTOR FIRST`](scaling.md#bfactor-first) | B-factor zero point |

## Files and output

| keyword | purpose |
|---|---|
| [`HKLIN`, `HKLOUT`, `XMLOUT`](files.md#hklin-hklout-xmlout) | filenames |
| [`OUTPUT`](files.md#output) | merged, unmerged, Scalepack output |
| [`UNMERGEDOUT`](files.md#unmergedout) | unmerged output filename |
| [`NAME`](files.md#name) | project, crystal and dataset names |
| [`TITLE`](files.md#title) | title |
| [`HKLREF`, `LABREF`](files.md#hklref-and-labref) | reference reflection file |
| [`XYZIN`](files.md#xyzin) | reference coordinates |
| [`ROGUES`](files.md#rogues) | outlier list filename |
| [`PLOT`](files.md#plot) | plot file formats |
| [`KEEP`](files.md#keep) | accept flagged observations |
