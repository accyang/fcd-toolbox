# Validation of release 1.0.0

Checks run on 25 December 2026 on one computer: Windows 10, 8 cores (16
threads); MATLAB R2026a (Update 5); Python 3.12.10 with NumPy 2.4.6, SciPy
1.18.0 and nibabel 5.4.2.

## Result

| Check | Outcome |
|---|---|
| Against the definitions | Equal to a voxel-by-voxel calculation: 9 maps of a simulated volume in each language, and cases with known answers |
| MATLAB against Python | Identical: the local and the global map of all 20 recordings |
| Against independent code | No difference from a calculation with SciPy at 4,000 voxels of two recordings |
| Global FCD against the laboratory's earlier script | The same count in all 557,490 voxels of 10 recordings (the earlier script also counts the voxel itself) |
| Local FCD against the laboratory's earlier script | Different, as intended: the earlier script did not grow clusters through voxels at the edge of the mask (section 1) |
| Self-tests | 7 groups in MATLAB and 7 tests in Python pass, also from the unpacked release archive |
| Python package | Builds, installs into a fresh environment and passes its tests there |

The recorded data are 20 resting-state fMRI recordings held by the
laboratory: 61 × 73 × 61 voxels of 3 mm, 195 volumes, preprocessed, analysed
within a grey-matter mask of 55,749 voxels. The mask file stores its x axis in
the opposite direction to the recordings.

## 1. The laboratory's earlier scripts

The earlier scripts were run unchanged on ten of the recordings. One
function that they call, `prcorr2`, is not in the laboratory's archive; a
stand-in with the same formula was used.

**Global FCD.** At all 557,490 mask voxels of the ten recordings, the earlier map
(correlation above 0.6) equals the new map plus 1 where the voxel has a valid
series, and both are 0 where it has not. The earlier script counted the voxel
itself. The same held for a threshold of 0.25 in the one recording in which it
was compared.

**Local FCD.** The values of the earlier script are lower:

| | Earlier script | Release 1.0.0 (26 neighbours) |
|---|---|---|
| Mean local FCD in the mask, mean of the ten recordings | 13.6 | 26.8 |
| Voxels without any local connection | 49.8% | 7.7% |

The earlier script counted the starting voxel; 1 was subtracted from its values
for this comparison. Its value was never higher than the new one: it was equal
in 50.1% of the voxels and lower in 49.9%. Across the voxels of a recording
the two maps correlated between 0.56 and 0.88 (median 0.76).

Most of the difference comes from the edge of the mask, not from the limit of
10 steps: in the one recording examined, the limit alone changed 3% of the
voxels (mean local FCD 14.6 against 15.3).

The cause is in the earlier function `fmri_lcm`. For a voxel that has a
neighbour outside the mask, the function computes a correlation with a series
of zeros, which is NaN, and the NaN makes the test that passes growth on fail.
Such a voxel can join a cluster but never adds its own neighbours, and as a
starting voxel it has no cluster. To confirm this, the rule was rebuilt on top
of the new code (growth only through voxels whose 26 neighbours are all valid
voxels of the mask, at most 10 steps, starting voxel counted). Its maps equal
those of the earlier script in 557,487 of the 557,490 voxels of the ten
recordings. The three others come from three pairs of voxels whose correlation
lies so close to 0.6 that the earlier script, which computed it in single
precision, decided the other way: with single-precision correlations the two
recordings concerned agree in every voxel.

In this mask 29,649 to 29,653 of the 55,749 voxels (53%) have all 26 neighbours
valid and inside the mask. The other 47% are the voxels that passed nothing on.

## 2. The counts follow the definitions

The self-tests of both languages build the same simulated volume (10 × 11 × 9
voxels, 60 time points, 347 voxels in the mask, one constant series and one
with a missing value) and compare the toolbox with a calculation that follows
the definitions one voxel at a time, using the correlation function of the
language (`corrcoef`, `numpy.corrcoef`):

| Map | Threshold | Neighbours | Step limit |
|---|---|---|---|
| Local | 0.6 | 26, 18 and 6 | none |
| Local | 0.4 | 26 | none |
| Local | 0.6 | 26 | 2 |
| Local | 0.8 | 6 | none |
| Global | 0.4, 0.6 and 0.8 | | |

All 9 maps (3,123 values) agree in both languages, and with the values stored
in `testdata/reference.json`. In this volume no correlation lies closer than
0.00001 to a threshold.

Further cases have answers that can be worked out by hand: a line of voxels
with correlations of exactly 1, 0.707, 0 and -1; voxels that touch only by an
edge or a corner; a limit on the growth steps; a gap in the mask; a constant
series and a series with NaN or Inf.

## 3. MATLAB and Python agree

`fcd_nifti` was run in both languages on the 20 recordings.
The maps were compared as they were written. The local maps were identical in
20 of 20 recordings and the global maps in 20 of 20, voxel for voxel, and the
files carry the same orientation.

## 4. An independent calculation

For 2,000 randomly chosen voxels in each of two recordings, the correlation of
the voxel with every voxel of the mask was computed from means and standard
deviations, the voxels above 0.6 were marked in a volume, and the connected
region that holds the voxel was found with `scipy.ndimage.label`, for 26, 18
and 6 neighbours. The size of the region less one was compared with
`fcd_local`, and the number of marked voxels with `fcd_global`. No value
differed, in any of the 4,000 voxels and any of the four maps.

## 5. Files in different orientations

The recordings are stored from right to left along x and the mask from left to
right. `fcd_nifti` detected this from the two headers in both languages and
gave maps that agree with the earlier scripts, which bring every image to one
orientation when they read it (section 1, global FCD). Applied as it is
stored, the mask would have been mirrored.

The self-tests write a simulated volume and its mask as NIfTI files, the mask
also mirrored along x and with x and y exchanged, and require the same maps in
all three cases. A mask with another voxel size is refused.

## 6. Example

`demo_fcd` simulates noise with two networks: one of two distant parts of 123
voxels each that share a signal, and one of 33 voxels. Both languages return
what the construction implies: local FCD 122 and global FCD 245 at the centre
of either part of the first network, 32 and 32 at the centre of the second,
and 0 outside.

## 7. Values on recorded data

Over the 20 recordings the mean local FCD within the mask ranged from 5.9 to
75.6 (median 20.3) and the mean global FCD from 10.8 to 171.9 (median 64.5).
The largest values were 3,361 (local) and 4,288 (global). Local FCD was never
above global FCD, and no voxel outside the mask had a value other than zero.
In one recording the mean local FCD was 15.3 with 26 neighbours, 14.9 with 18
and 13.4 with 6.

The values differ much between recordings. The studies divide each map by its
mean before statistics (section 6 of [METHODS.md](METHODS.md)).

These figures describe the output of the toolbox on one dataset. They are not
results of a study.

## 8. Speed

Seconds for one recording (55,731 voxels with a valid series, 195 volumes) on
the test computer.

| Step | Earlier scripts | 1.0.0, MATLAB | 1.0.0, Python |
|---|---|---|---|
| Global FCD | 22.5 | 8.3 | 13.4 |
| Local FCD, 26 neighbours | 39.7 | 6.1 | 7.5 |
| Local FCD, 18 neighbours | – | 4.9 | 6.1 |
| Local FCD, 6 neighbours | – | 2.7 | 3.2 |
| `fcd_nifti`: both maps, with reading and writing | – | 14.5 | 21.2 |

The earlier local script ran on 8 parallel workers and, because of the rule
described in section 1, grew smaller clusters. Over the ten recordings the
earlier scripts took 23 s for the global map (median) and 26 s for the local
map (median; range 13 to 78).

The time for global FCD grows with the square of the number of voxels, and
both maps take longer when more voxels are connected.

## 9. Packaging

- The release archive was unpacked into an empty folder and the self-tests of
  both languages were run from there.
- The Python package was built as a wheel and installed into a fresh virtual
  environment, which used the NumPy, SciPy and nibabel of the test computer;
  the tests passed against the installed package.

## 10. Not tested

- Agreement with other implementations of FCD (AFNI's `3dLFCD` and
  `3dDegreeCentrality`, BRANT) or with the original code of Tomasi and Volkow,
  which was not available to us.
- Data at other resolutions. The algorithm does not depend on the voxel size,
  but time and memory grow quickly with the number of voxels.
- MATLAB releases other than R2026a. The code uses no feature newer than
  R2017b, but older releases were not run. Octave was not tried.
- Python versions other than 3.12, and operating systems other than Windows.
- Masks that differ from the data by more than the order and direction of the
  axes; they are refused, not resampled.
