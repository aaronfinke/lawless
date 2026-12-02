# Scaling algorithm

For each reflection \(h\) there are observations \(I_{hl}\) with estimated
standard deviations \(\sigma_{hl}\), which define weights \(w_{hl}\). The inverse
scale factor \(g_{hl}\) puts each observation on a common scale, as
\(I_{hl}/g_{hl}\). It is found by minimising [^hrs]

\[
\Psi = \sum_h \sum_l w_{hl}\left(I_{hl} - g_{hl}\,\langle I_h\rangle\right)^2
\]

where \(\langle I_h\rangle\) is the current best estimate of the true intensity,

\[
\langle I_h\rangle = \frac{\sum_l w_{hl}\,g_{hl}\,I_{hl}}{\sum_l w_{hl}\,g_{hl}^2}.
\]

[^hrs]: Hamilton, Rollett & Sparks, *Acta Cryst.* **18**, 129–130 (1965).

## Scaling to a reference

An alternative, selected with `REFINE REFERENCE`, scales to an external
reference dataset, minimising

\[
\sum_h \sum_l w_{hl}\left(I_{hl} - g_{hl}\,I_h^\mathrm{ref}\right)^2,
\qquad
w_{hl} = \frac{1}{\mathrm{var}(I_{hl}) + \mathrm{var}(I_h^\mathrm{ref})}.
\]

This might be useful, for example, to scale long-wavelength data with high
absorption to a short-wavelength set from a similar crystal. Reference
intensities come from a merged MTZ file given as `HKLREF`. Amplitudes are
accepted and squared, but amplitudes from the French–Wilson ("truncate")
procedure are seriously biased for weak intensities, so they are deprecated. A
reference from coordinates (`XYZIN`) is not accepted for refinement, as it did
not work well in limited tests. See [`REFINE`](../keywords/scaling.md#refine)
and [`HKLREF`](../keywords/files.md#hklref-and-labref).

## The scale factor

Each observation belongs to a *run*, which has its own set of scale
parameters; typically a continuous rotation of one crystal about one axis. The
inverse scale is

\[
g_{hl} = T_{hl}\,C_{hl}\,S_{hl}\,D_{hl}\,w(\lambda_{hl})
\]

where \(T\) is the relative B-factor, \(C\) the primary scale, \(S\) the
spherical-harmonic surface (absorption), \(D\) the detector tile correction,
and \(w(\lambda)\) the [wavelength normalisation](../guide/wavelength-normalisation.md),
added by lawless.

### B-factor

For each run, relative B-factors \(B_i\) are determined at intervals in
"time" \(t_i\) (rotation angle, if no independent time is available). For an
observation at time \(t_l\),

\[
B = \frac{\sum_i p(\delta t_i)\,B_i}{\sum_i p(\delta t_i)},
\qquad
\delta t_i = t_l - t_i,
\qquad
p(\delta t) = \exp\!\left(-\frac{\delta t^2}{V_t}\right)
\]

where \(V_t\) controls the smoothness of the interpolation, and

\[
T_{hl} = \exp(2 s B), \qquad s = (\sin\theta/\lambda)^2.
\]

### Primary scale

For each run, scale factors \(C_z\) are determined at intervals on the rotation
angle \(z\). For an observation at \(z_0\),

\[
C_{hl}(z_0) = \frac{\sum_z p(\delta z)\,C_z}{\sum_z p(\delta z)},
\qquad
\delta z = z - z_0,
\qquad
p(\delta z) = \exp\!\left(-\frac{\delta z^2}{V_z}\right).
\]

With `SCALES BATCH` the scale is discontinuous: one scale factor per batch.

### Surface (absorption) correction

The optional surface factor \(S_{hl}\) is a sum of spherical harmonics in the
direction of the secondary beam, either in the camera spindle frame
(`SECONDARY`) or in the crystal frame, permuted to put a*, b* or c* along the
polar axis (`ABSORPTION`).

**`SECONDARY`** (camera frame):

\[
\mathbf{s} = [\Phi][UB]\mathbf{h},
\qquad
\mathbf{s}_2 = \mathbf{s} - \mathbf{s}_0,
\qquad
\mathbf{s}_2' = [\Phi]^{-1}\mathbf{s}_2
\]

**`ABSORPTION`** (permuted crystal frame):

\[
\mathbf{s}_2' = [Q]^{-1}[U]^{-1}[\Phi]^{-1}\mathbf{s}_2
\]

where \([\Phi]\) is the spindle rotation, \([U]\) the orientation matrix,
\([B]\) the orthogonalisation matrix, and \([Q]\) a permutation putting h, k or
l along z (see `POLE`). With \(\mathbf{s}_2' = (x, y, z)\),

\[
\theta_\mathrm{polar} = \arctan\frac{\sqrt{x^2 + y^2}}{z},
\qquad
\varphi_\mathrm{polar} = \arctan\frac{y}{x},
\]

\[
S_{hl} = 1 + \sum_{l=1}^{l_\mathrm{max}} \sum_{m=-l}^{l} C_{lm}\,Y_{lm}(\theta_\mathrm{polar}, \varphi_\mathrm{polar}).
\]

- The initial 1 is the \(l = 0\) term with a fixed coefficient.
- There are \((l_\mathrm{max} + 1)^2 - 1\) terms.
- Even-\(l\) terms are centrosymmetric, odd terms antisymmetric.
- Restraining all terms towards zero (`TIE SURFACE`) limits the anisotropic
  correction. This should always be done.

For Laue data, lawless computes \(\mathbf{s}\) using each observation's own
wavelength rather than the batch wavelength. See
[The scale model](../guide/scale-model.md#laue-geometry-and-the-secondary-beam).

### CCD tile correction

A correction for tiled CCD detectors, for the underestimation of spots near
tile corners. For a spot at \((x, y)\) relative to the tile centre, normalised
by the tile width so that \(x\) and \(y\) run from −1 to +1, and distance
\(d = \sqrt{(x - x_0)^2 + (y - y_0)^2}\) from the refined centre
\((x_0, y_0)\),

\[
D = A\,f(z) + 1 - A,
\qquad
z = \frac{2}{w}(d - r - w),
\qquad
f(z) = \tfrac12\,\mathrm{erfc}(z)
\]

so that \(D = 1\) in the centre of the tile and falls off towards the edges and
corners. \(r\) is where the scale starts to fall from 1, \(w\) the width of the
fall-off, and \(A\) its amplitude, which varies with azimuth
\(\phi = \tan^{-1}(y/x)\) as

\[
A = A_0\{a\cos\phi + b\sin\phi + c\cos 2\phi + d\sin 2\phi\}.
\]

The refined parameters per tile are \(r, w, A_0, x_0, y_0, a, b, c, d\). By
default (`TIE TILE`) \(A_0\), \(a\)–\(d\) and \(x_0, y_0\) are restrained to 0;
\(r\) and \(w\) to targets (default 0.70, 0.40; `TIE TARGETTILE`); and \(r\),
\(w\) and \(A_0\) to be similar across tiles. Five SDs control the restraints,
for \(r\), \(w\), \(A_0\), \(x_0y_0\) and \(abcd\); an SD of 0 switches a
restraint off.

## Refinement

The parameters are refined by BFGS (or, not recommended, Fox–Holmes least
squares), in two rounds: a first round with a simplified model on strong
reflections selected by \(I/\sigma\), then outlier rejection, then the main
scaling with the full model on reflections selected by \(E^2\). See
[`REFINE`](../keywords/scaling.md#refine). For Laue data a wavelength pre-pass
comes first; see [Scaling Laue data](../getting-started/workflow.md#what-lawless-does).
