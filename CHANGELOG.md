# Changelog

## 1.0.0 — 2026-12-25

First release. It replaces the laboratory's working scripts for functional
connectivity density, which had not been published and carried no version,
licence or citation.

### What it contains

- `fcd_local`: local FCD after Tomasi and Volkow (2010), with the choice of 6,
  18 or 26 neighbours and an optional limit on the number of growth steps.
- `fcd_global`: global FCD after Tomasi and Volkow (2011).
- `fcd_nifti`: both maps from a 4-D NIfTI file, written as NIfTI.
- A MATLAB and a Python implementation (package `fcdtoolbox`) with the same
  function names and the same results.
- Self-tests for both languages with shared expected values, an example, and
  the documents in `docs/`.
- Licence, citation file and this changelog.

### Differences from the earlier scripts

- **Local FCD gives different values.** The earlier script let a cluster grow
  only through voxels whose 26 neighbours were all inside the mask, stopped
  after 10 growth steps and counted the starting voxel. This release follows
  the description in the method papers: every voxel of a cluster passes growth
  on, there is no limit by default, and the starting voxel is not counted.
- **Global FCD is the same count**, without the voxel itself: values are lower
  by 1 than those of the earlier script.
- Both functions take any number of volumes and any mask. The earlier scripts
  were written for 195 volumes and a mask file with a fixed name.
- A voxel whose series contains NaN or Inf, or is constant, gets 0 in both
  maps.
- `fcd_nifti` matches a mask that is stored in another orientation to the data
  and writes the maps on the grid of the data.
- No toolbox is needed for `fcd_local` and `fcd_global`. The earlier scripts
  needed the Statistics and Machine Learning Toolbox and two third-party
  packages, and used the Parallel Computing Toolbox for speed.

### Not carried over

- The maps of the mean correlation, of correlations above 0.25 and of
  correlations below -0.6 that the earlier global script also wrote. The
  threshold of `fcd_global` can be set to 0.25.
- The scripts for the long-range map. It is the difference of the two maps.
