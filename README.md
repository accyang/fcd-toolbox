# FCD toolbox — functional connectivity density for MATLAB and Python

| | |
|---|---|
| Version | 1.0.0 |
| Released | 25 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/fcd-toolbox> |
| Web page | <https://precisionpsychiatry.org/tools/functional-connectivity-density/> |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

Functional connectivity density (FCD) mapping counts, for every voxel of a
resting-state fMRI recording, how many other voxels it is functionally
connected with. It needs no seed region and no prior hypothesis, and it shows
where the hubs of the brain's functional network lie. The method is by Tomasi
and Volkow (2010, 2011).

The toolbox computes the two basic maps, in MATLAB and in Python, with the same
function names and the same results in both:

- **Local FCD**: the number of connected voxels that can be reached from a
  voxel through neighbouring voxels (its local cluster).
- **Global FCD**: the number of connected voxels anywhere in the brain.

Two voxels are connected if the correlation of their time series is above 0.6.
The difference between the two maps is the long-range FCD.

The toolbox starts from preprocessed data. It does no preprocessing, smoothing
or statistics.

## Functions

| Function | What it returns |
|---|---|
| `fcd_local(data, mask)` | Local FCD map |
| `fcd_global(data, mask)` | Global FCD map |
| `fcd_nifti(boldfile, maskfile, outprefix)` | Both maps from a 4-D NIfTI file, written as NIfTI images |

`data` is a 4-D array (x, y, z, time) and `mask` a 3-D array; voxels of the
mask that are not zero are analysed.

## Install

**MATLAB.** Add the `matlab` folder to the path. `fcd_local` and `fcd_global`
need no toolbox; `fcd_nifti` reads and writes NIfTI files with the Image
Processing Toolbox. The code is written for R2017b or later and was tested on
R2026a.

```matlab
addpath('path/to/fcd-toolbox/matlab');
```

**Python.** Install from the toolbox folder. Python 3.9 or later and NumPy are
required.

```bash
pip install .             # NumPy only
pip install ".[nifti]"    # also installs nibabel, for fcd_nifti
```

## Quick start

MATLAB:

```matlab
% from files: writes sub01_lfcd.nii and sub01_gfcd.nii
fcd_nifti('sub01_rest.nii', 'grey_mask.nii', 'sub01');

% from arrays
l = fcd_local(V, M);                        % V: x, y, z, time;  M: x, y, z
g = fcd_global(V, M);
longrange = g - l;

l6 = fcd_local(V, M, 'Connectivity', 6);    % neighbours share a face
```

Python:

```python
from fcdtoolbox import fcd_local, fcd_global, fcd_nifti

# from files: writes sub01_lfcd.nii and sub01_gfcd.nii
l, g = fcd_nifti("sub01_rest.nii", "grey_mask.nii", "sub01")

# from arrays
l = fcd_local(v, m)                         # v: x, y, z, time;  m: x, y, z
g = fcd_global(v, m)
longrange = g - l

l6 = fcd_local(v, m, connectivity=6)        # neighbours share a face
```

`examples/demo_fcd` simulates a small volume with two networks and shows how
the two maps differ.

## Settings

| Option (MATLAB / Python) | Default | Meaning |
|---|---|---|
| `'Threshold'` / `threshold` | 0.6 | Correlations greater than this are connections |
| `'Connectivity'` / `connectivity` | 26 | Local FCD: neighbours share a face, an edge or a corner (26), a face or an edge (18), or a face (6) |
| `'MaxSteps'` / `max_steps` | no limit | Local FCD: largest number of growth steps |
| `'Normalize'` / `normalize` | false | `fcd_nifti`: divide each map by its mean over the mask |

The settings of the laboratory's studies, and of the method papers, are in
[docs/PUBLICATIONS.md](docs/PUBLICATIONS.md). Definitions and the choices built
into the functions are in [docs/METHODS.md](docs/METHODS.md).

## Four things to know before you use it

**Do not smooth the data first.** Spatial smoothing makes neighbouring voxels
alike and raises local FCD. The studies smoothed the FCD maps afterwards.

**The mask is part of the result.** Connections are counted among the voxels of
the mask, and a local cluster cannot leave it. Use one mask for all recordings
that you compare.

**The mask and the data must be on the same grid.** Two NIfTI files of the same
space can store their axes in opposite directions; a mask applied as stored is
then mirrored. `fcd_nifti` checks the two headers and reorders the mask. If you
read the files yourself and call `fcd_local` or `fcd_global`, this is yours to
check.

**The method papers leave details open.** They do not say which voxels count as
neighbours, or whether a voxel counts itself. This toolbox uses 26 neighbours
by default and does not count the voxel itself; other programs differ (AFNI's
3dLFCD uses 6 neighbours by default). State your settings when you report
results.

## If you used the laboratory's earlier scripts

- Global FCD is the same count, without the voxel itself: values are lower by 1.
- **Local FCD is not the same.** The earlier script let a cluster grow only
  through voxels whose 26 neighbours were all inside the mask, and stopped
  after 10 steps. This toolbox follows the description in the method papers.
  See section 9 of [docs/METHODS.md](docs/METHODS.md) and section 1 of
  [docs/VALIDATION.md](docs/VALIDATION.md).

## Validation

Both maps were compared with a voxel-by-voxel calculation from the definitions
on a simulated volume, and with an independent calculation with SciPy on
recorded data; no value differed. On 20 resting-state recordings the MATLAB
and Python versions wrote identical local and global maps. Global FCD equals
that of the laboratory's earlier script in every voxel of 10 recordings, apart
from the voxel itself. Local FCD differs from the earlier script, which did
not grow clusters through voxels at the edge of the mask.

Details, and what was not tested, are in
[docs/VALIDATION.md](docs/VALIDATION.md). To run the self-tests:

```matlab
addpath('path/to/fcd-toolbox/matlab/tests');
run_tests
```

```bash
cd python
python -m unittest discover -s tests
```

## How to cite

Please cite the papers that define the method, and name the toolbox, its
version and your settings so that others can reproduce your analysis.

The method:

- Local FCD: Tomasi D, Volkow ND. Functional connectivity density mapping.
  *Proc Natl Acad Sci U S A*. 2010;107(21):9885-9890.
  [doi:10.1073/pnas.1001414107](https://doi.org/10.1073/pnas.1001414107)
- Global FCD: Tomasi D, Volkow ND. Functional connectivity hubs in the human
  brain. *Neuroimage*. 2011;57(3):908-917.
  [doi:10.1016/j.neuroimage.2011.05.024](https://doi.org/10.1016/j.neuroimage.2011.05.024)
- Short- and long-range FCD: Tomasi D, Volkow ND. Aging and functional brain
  networks. *Mol Psychiatry*. 2012;17(5):549-558.
  [doi:10.1038/mp.2011.81](https://doi.org/10.1038/mp.2011.81)

The toolbox:

> Yang AC. FCD toolbox: local and global functional connectivity density for
> MATLAB and Python, version 1.0.0. Laboratory of Precision Psychiatry,
> National Yang Ming Chiao Tung University and Taipei Veterans General
> Hospital; 2026. https://precisionpsychiatry.org/tools/

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## Licence

Copyright 2026 National Yang Ming Chiao Tung University and Taipei Veterans
General Hospital. The toolbox is released under the
[BSD 3-Clause License](LICENSE): it may be used, changed and redistributed, in
source or binary form and for any purpose, provided that the copyright notice
and the licence text are kept. The names of the copyright holders and
contributors may not be used to promote derived products without permission.

All code in this release was written for it. No third-party code is included,
and no brain atlas or mask.

## Contact

Questions and bug reports: <https://precisionpsychiatry.org/contact/>

## Contents

```
README.md  LICENSE  CITATION.cff  CHANGELOG.md  VERSION  pyproject.toml
matlab/      fcd_local.m  fcd_global.m  fcd_nifti.m
             private/  examples/  tests/
python/      src/fcdtoolbox/  examples/  tests/
testdata/    expected values shared by the self-tests of both languages
docs/        METHODS.md  PUBLICATIONS.md  VALIDATION.md
```
