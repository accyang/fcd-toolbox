# Methods

What the toolbox computes and the choices built into it. Full references are in
[PUBLICATIONS.md](PUBLICATIONS.md).

## 1. Input

- **Data**: a preprocessed 4-D fMRI array, x by y by z by time. The toolbox
  does no preprocessing. The studies listed in PUBLICATIONS.md realigned and
  normalised the images, regressed out nuisance signals and band-pass filtered
  them first. They did **not** smooth the images before computing FCD;
  smoothing raises the correlation between neighbours and with it the local
  FCD. They smoothed the FCD maps afterwards.
- **Mask**: a 3-D array of the size of one volume. Voxels that are not zero are
  analysed. Connections are counted among the voxels of the mask only, so the
  mask is part of the definition: use the same mask for all recordings that
  are to be compared. The laboratory's studies used a grey-matter mask; Tomasi
  and Volkow used all brain voxels with a temporal signal-to-noise ratio of at
  least 50.

At least 3 volumes are required. The functions accept any number above that,
but a correlation estimated from few volumes is unreliable; the method papers
required more than 100.

## 2. Functional connection

Two voxels are functionally connected if the Pearson correlation of their time
series is **greater than** the threshold, 0.6 by default. Tomasi and Volkow
(2010) chose 0.6 and report that thresholds below 0.4 gave more false positives
and thresholds above 0.7 lower sensitivity. A negative correlation is not a
connection, however strong.

## 3. Local FCD: `fcd_local`

The local cluster of a voxel x0 is grown from x0 (Tomasi and Volkow, 2010,
2011):

1. A neighbour of x0 joins the cluster if it is connected with x0.
2. A neighbour of any voxel already in the cluster joins it on the same
   condition: it is connected **with x0**. A voxel that correlates with its
   neighbour in the cluster but not with x0 stays out.
3. Step 2 is repeated until no voxel can be added.

The local FCD of x0 is the number of voxels in its cluster. A cluster cannot
leave the mask.

The papers leave three points open. The choices made here:

- **Which voxels are neighbours.** The papers say "adjacent" without saying
  whether voxels must share a face, or may share only an edge or a corner. The
  default here is 26 neighbours (face, edge or corner), which is what the
  laboratory's scripts used. `'Connectivity'` (`connectivity` in Python) can be
  set to 18 (face or edge) or 6 (face). The program 3dLFCD of AFNI uses 6 by
  default. With fewer neighbours the local FCD is equal or lower.
- **Whether x0 is counted.** It is not: the local FCD is the number of *other*
  voxels in the cluster, as global FCD is the number of connections with all
  *other* voxels. Add 1 for the other convention.
- **When growth stops.** When no voxel can be added, as the papers say.
  `'MaxSteps'` (`max_steps`) can limit the number of growth steps, that is, the
  length of the longest path from x0 to a voxel of its cluster.

## 4. Global FCD: `fcd_global`

The global FCD of a voxel is the number of other voxels inside the mask that
are connected with it, wherever they lie (Tomasi and Volkow, 2011). It is the
degree of the voxel in the thresholded correlation network.

The local cluster of a voxel is part of what global FCD counts, so local FCD is
never larger than global FCD.

The work grows with the square of the number of voxels: every pair of voxels is
correlated once per direction. See section 8 of [VALIDATION.md](VALIDATION.md)
for the time taken.

## 5. Long-range FCD

Long-range FCD is global FCD minus local FCD (Tomasi and Volkow, 2012): the
connections of a voxel that lie outside its local cluster. Local FCD is also
called short-range FCD. Subtract the two maps before any normalisation.

## 6. Normalisation and smoothing

FCD values depend on the scanner, the preprocessing and the mask. The studies
in PUBLICATIONS.md therefore divided each map by its mean over the brain
before statistics, and smoothed it with an 8-mm kernel. `fcd_nifti` divides the
two maps by their means over the mask when `'Normalize'` is true. Smoothing is
not part of the toolbox.

## 7. Voxels without a valid series

A voxel inside the mask whose series contains NaN or Inf, or is constant, has
no correlation with anything. Its FCD is 0, it joins no cluster and it is not
counted for any other voxel. Preprocessed images often hold such voxels at the
edge of the field of view.

## 8. Files: `fcd_nifti`

`fcd_nifti` reads a 4-D NIfTI image and a mask, computes both maps and writes
them as NIfTI images on the grid of the data.

**Orientation.** Two images of the same brain space are often stored with
their axes in a different order or direction, for example one from left to
right and the other from right to left. Both headers are correct, but the two
arrays do not correspond voxel for voxel, and a mask applied as it is stored
would be mirrored. `fcd_nifti` compares the orientation in the two headers and
reorders the mask to the data. If the two grids differ in any other way (voxel
size, rotation, a shift of part of a voxel) it stops with an error: resample
the mask to the data first.

`fcd_local` and `fcd_global` take arrays and cannot check this. If you read
the files yourself, make sure that the mask and the data are on the same grid
in the same orientation.

## 9. Relation to the laboratory's earlier scripts

The toolbox was written anew. Compared with the scripts used in the laboratory
before (see section 1 of [VALIDATION.md](VALIDATION.md) for the numbers):

- **Global FCD** is the same count. The earlier script also counted the voxel
  itself, so its values are higher by 1.
- **Local FCD differs.** The earlier script let a cluster grow only through
  voxels whose 26 neighbours were all inside the mask and had a valid series.
  A voxel at the edge of the mask could join a cluster but passed nothing on,
  and a voxel at the edge of the mask as starting point had no cluster at all.
  With a grey-matter mask, which is thin, this concerns about half of the
  voxels. The script also stopped after 10 growth steps and counted the
  starting voxel. This toolbox follows the description in the method papers:
  every voxel of a cluster passes growth on, without a limit.
- The earlier scripts read images with a function that brings them to a common
  orientation. `fcd_nifti` matches the mask to the data instead (section 8).

## 10. How it is computed

Each series is centred and scaled to unit length, so that the correlation of
two voxels is the sum of the products of their values.

- **Global FCD**: the correlations of a block of voxels with all voxels are
  computed as one matrix product and counted, block after block.
- **Local FCD**: the clusters of a block of voxels are grown together. In each
  step the neighbours of the voxels added in the step before are collected,
  each pair of starting voxel and candidate is correlated once, and the
  candidates above the threshold are added.

All arithmetic is in double precision. The size of the blocks changes memory
and speed, not the result.

MATLAB and Python perform the same operations, but sums may be taken in a
different order, so a correlation can differ in its last digits. A count
differs only if a correlation lies within that rounding error of the
threshold; in the validation the maps of the two languages were identical.

## 11. Other implementations

AFNI computes local FCD with the program `3dLFCD` and global FCD (degree
centrality) with `3dDegreeCentrality`; the BRANT toolbox for MATLAB computes
local, global and long-range FCD. This toolbox was not compared with them.

## 12. Not included

- Preprocessing, smoothing and statistics.
- Masks by signal-to-noise ratio.
- Weighted FCD (the sum of the correlations instead of the count), and FCD of
  negative correlations.
