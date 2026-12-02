# Lorentz correction

```
LORENTZ [<p>]

LORENTZ          I' = I sin²θ             geometric Laue factor (p = 0)
LORENTZ 4        I' = I sin²θ / λ⁴        time-of-flight convention
LORENTZ <p>      I' = I sin²θ / λᵖ
```

\[
I' = I\,\frac{\sin^2\theta}{\lambda^p},
\qquad \sin\theta = \frac{\lambda}{2d}
\quad\Rightarrow\quad
\sin^2\theta = \frac{\lambda^2}{4d^2}
\]

`LORENTZ` applies the Laue Lorentz correction to the intensities **on input,
before anything else is done with them**: to `I` and `SIGI`, and to the
profile-fitted pair `IPR` and `SIGIPR` when present. The optional number \(p\)
is the power of wavelength; it defaults to 0. Without the keyword no correction
is made.

## Off unless you ask for it

Nothing infers the correction, not even [`PROBE`](neutrons.md). Integration
programs differ over whether they have already applied it — LAUEGEN has not,
LSCALE has, and some time-of-flight pipelines (MaNDi, for example) apply it at
integration — and applying it twice is as wrong as not applying it at all.
Whether the correction is already present is a property of the file, not of
the radiation, so you have to say.

## The power matters less than it looks

`p = 0` and `p = 4` describe the same physics. For a Laue spot

\[
I \propto \Phi(\lambda)\,\lambda^4\,\frac{|F|^2}{2\sin^2\theta}
\]

and the two conventions differ only in where the \(\lambda^4\) is booked.
LAUEGEN and LSCALE fold it into the wavelength normalisation curve and correct
only the geometric \(\sin^2\theta\); the time-of-flight convention separates it
out, because the incident spectrum is measured independently.

Since \(\lambda^p\) is a pure function of wavelength, the
[normalisation curve](wavelength-normalisation.md) absorbs whichever you leave
in. On LADI-III data the two settings give R-merge 0.829 and 0.828, and the
fitted curve tilts to compensate (0.136 → 0.137 across the band with `p = 0`,
0.254 → 0.079 with `p = 4`).

What the correction really supplies is the **\(\sin^2\theta\) part**, which
carries the only resolution dependence and which no other term in the scale
model can absorb: the relative B-factor has the wrong functional form.

## What to expect

- It does **not** change the internal consistency of the scaling. The factor is
  a monomial in \(\lambda\) and \(d\), so its wavelength part is degenerate with
  the normalisation curve, and its resolution part is constant within a
  reflection and cancels from every per-shell statistic.
- It **does** re-weight the resolution shells in the overall statistics, and
  the effect can be large. On LADI-III the correction spans a factor of ~250
  between 28 and 1.8 Å, and overall R-merge moves from 0.444 to 0.829 while
  every shell stays put. That is re-weighting, not a loss of quality; see
  [Comparing runs](comparing-runs.md).
- The `SCALEUSED` column of the unmerged output holds the scale only, not the
  Lorentz factor.

Observations with no usable wavelength or resolution cannot be corrected; they
are rejected and counted in the log.
