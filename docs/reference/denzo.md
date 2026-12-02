# Data from Denzo

Data integrated with Denzo may be scaled and merged with lawless (as with
aimless) as an alternative to Scalepack, or unmerged output from Scalepack may
be used. Both have limitations.

Denzo is often run refining the cell and orientation for each image
independently, with post-refinement done in Scalepack. That post-refinement is
essential. Either reintegrate the images with the cell fixed, or use unmerged
output from Scalepack. The Denzo or Scalepack output must be converted to a
multi-record MTZ file with COMBAT, or with POINTLESS (Scalepack output only).

- **Denzo output**: partially recorded reflections may be a problem, as it is
  hard to determine reliably that all the parts of a partial are present to sum
  together.
- **Unmerged Scalepack output**: most of the geometric information about how
  the observations were collected is lost, so many scaling options are not
  available. Only `SCALES BATCH` can be used, though simultaneous scaling of
  several wavelengths or derivatives may still be useful.
