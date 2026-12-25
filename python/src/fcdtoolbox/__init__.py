"""fcdtoolbox: functional connectivity density maps of resting-state fMRI.

>>> from fcdtoolbox import fcd_local, fcd_global
>>> l = fcd_local(data, mask)        # data: x, y, z, time; mask: x, y, z
>>> g = fcd_global(data, mask)

Functions
---------
fcd_local     local FCD: size of the cluster of connected voxels around each voxel
fcd_global    global FCD: number of connected voxels anywhere in the mask
fcd_nifti     both maps from a 4-D NIfTI file, written as NIfTI (needs nibabel)

The MATLAB functions of the same names give the same numbers.
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from ._core import fcd_global, fcd_local, fcd_nifti
from ._version import __version__

__all__ = ["fcd_local", "fcd_global", "fcd_nifti", "__version__"]
