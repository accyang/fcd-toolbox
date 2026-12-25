"""Functional connectivity density (FCD) maps of resting-state fMRI data.

Local FCD and global FCD after Tomasi and Volkow (2010, 2011).  The functions
give the same numbers as the MATLAB functions of the same names in this
toolbox.

FCD toolbox 1.0.0 (2026-12-25)
Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from __future__ import annotations

import math

import numpy as np

from ._version import __version__

__all__ = ["fcd_local", "fcd_global", "fcd_nifti"]


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def _check_threshold(threshold):
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float, np.integer, np.floating)) \
            or not -1 <= threshold < 1:
        raise ValueError("threshold must be a number from -1 to less than 1")
    return float(threshold)


def _check_block(block_size):
    if block_size is None:
        return None
    if isinstance(block_size, bool) or not isinstance(block_size, (int, np.integer)) or block_size < 1:
        raise ValueError("block_size must be a positive whole number")
    return int(block_size)


def _prepare(data, mask):
    """Check the input and return normalised time series.

    Returns ``z`` (voxels by volumes; each row has zero mean and unit length,
    so that the correlation of two voxels is the product of their rows),
    ``coords`` (voxels by 3: the position of each analysed voxel) and the
    shape of the volume.  A voxel is analysed if it is inside the mask and its
    series is finite and not constant.
    """
    data = np.asarray(data)
    mask = np.asarray(mask)
    if data.dtype.kind not in "fiub" or data.ndim != 4:
        raise ValueError("data must be a real 4-D array: x, y, z and time")
    if mask.ndim == 4 and mask.shape[3] == 1:
        mask = mask[..., 0]
    if mask.dtype.kind not in "fiub" or mask.ndim != 3:
        raise ValueError("mask must be a real 3-D array")
    if mask.shape != data.shape[:3]:
        raise ValueError("mask must have the shape of one volume of data")
    if data.shape[3] < 3:
        raise ValueError("data must have at least 3 volumes")
    if mask.dtype.kind == "f" and np.isnan(mask).any():
        raise ValueError("mask must not contain nan")
    inside = mask != 0
    if not inside.any():
        raise ValueError("mask is empty")

    x = np.array(data[inside], dtype=np.float64)           # voxels by volumes
    coords = np.argwhere(inside)
    ok = np.isfinite(x).all(axis=1)
    ok[ok] = x[ok].max(axis=1) > x[ok].min(axis=1)
    x = x[ok]
    coords = coords[ok]
    x -= x.mean(axis=1, keepdims=True)
    x /= np.sqrt(np.sum(x * x, axis=1, keepdims=True))
    return x, coords, mask.shape


def _neighbours(shape, coords, connectivity):
    """Table of the neighbours of every analysed voxel.

    Row i lists the neighbours of voxel i as row numbers of ``coords``; an
    entry is -1 where the neighbour lies outside the volume or is not an
    analysed voxel.
    """
    shared_max = {6: 1, 18: 2, 26: 3}[connectivity]
    offsets = [(dx, dy, dz)
               for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)
               if 1 <= (dx != 0) + (dy != 0) + (dz != 0) <= shared_max]
    n = coords.shape[0]
    position = np.full(shape, -1, dtype=np.int64)
    position[coords[:, 0], coords[:, 1], coords[:, 2]] = np.arange(n)
    nbr = np.full((n, len(offsets)), -1, dtype=np.int64)
    limit = np.array(shape)
    for j, offset in enumerate(offsets):
        c = coords + np.array(offset)
        inside = np.all((c >= 0) & (c < limit), axis=1)
        nbr[inside, j] = position[c[inside, 0], c[inside, 1], c[inside, 2]]
    return nbr


def _pair_corr(z, a, b):
    """Correlation of the voxel pairs (a[i], b[i]), computed in pieces."""
    r = np.empty(a.shape[0])
    piece = max(1, (1 << 23) // z.shape[1])
    for first in range(0, a.shape[0], piece):
        p = slice(first, first + piece)
        r[p] = np.einsum("ij,ij->i", z[a[p]], z[b[p]])
    return r


def _mask_on_grid(mask, mask_affine, data_shape, data_affine):
    """Put a mask on the voxel grid of the data.

    Two images of the same brain are often stored with a different order or
    direction of the axes, for example left-to-right against right-to-left.
    Their arrays then do not correspond voxel for voxel although both headers
    are correct.  The mask is reordered when the two grids differ only by the
    order and direction of the axes and by a shift of whole voxels; for any
    other difference a ValueError is raised.  Data voxels that lie outside the
    mask image are false.
    """
    m = np.linalg.solve(np.asarray(mask_affine, dtype=float), np.asarray(data_affine, dtype=float))
    r, t = m[:3, :3], m[:3, 3]
    rr, tr = np.rint(r), np.rint(t)
    if (np.abs(r - rr) > 1e-3).any() or (np.abs(t - tr) > 0.05).any() \
            or not (np.abs(rr).sum(axis=0) == 1).all() or not (np.abs(rr).sum(axis=1) == 1).all():
        raise ValueError("the mask is not on the voxel grid of the data (different voxel size, "
                         "rotation or position); resample the mask to the data first")
    index, inside, source = [], [], []
    for a in range(3):
        q = int(np.flatnonzero(rr[a])[0])                 # data axis that mask axis a follows
        i = (rr[a, q] * np.arange(data_shape[q]) + tr[a]).astype(np.int64)
        ok = (i >= 0) & (i <= mask.shape[a] - 1)
        i[~ok] = 0
        index.append(i)
        inside.append(ok)
        source.append(q)
    out = (mask[np.ix_(*index)] != 0) & inside[0][:, None, None] & inside[1][None, :, None] \
        & inside[2][None, None, :]
    return np.transpose(out, np.argsort(source))


def _to_volume(values, coords, shape):
    out = np.zeros(shape)
    out[coords[:, 0], coords[:, 1], coords[:, 2]] = values
    return out


# --------------------------------------------------------------------------
# Global FCD
# --------------------------------------------------------------------------
def fcd_global(data, mask, *, threshold=0.6, block_size=None):
    """Global functional connectivity density (gFCD) of every voxel.

    For every voxel inside the mask, the number of other voxels inside the
    mask whose time series correlates with it above ``threshold`` (Pearson
    correlation).

    Parameters
    ----------
    data : array_like, shape (x, y, z, time)
        Preprocessed fMRI data.
    mask : array_like, shape (x, y, z)
        Voxels that are not zero are analysed.
    threshold : float, default 0.6
        Correlations greater than this count as connections.
    block_size : int, optional
        Number of voxels correlated with all others at a time.  It affects
        memory and speed, not the result.  By default it is chosen to use
        about 250 MB.

    Returns
    -------
    ndarray, shape (x, y, z)
        The map, zero outside the mask.  A voxel whose series contains nan or
        inf, or is constant, is left out: its value is 0 and it is not
        counted for any other voxel.

    Notes
    -----
    The time needed grows with the square of the number of voxels.

    Examples
    --------
    >>> import nibabel as nib, numpy as np
    >>> from fcdtoolbox import fcd_global
    >>> v = np.asarray(nib.load("sub01_rest.nii").dataobj)
    >>> m = np.asarray(nib.load("grey_mask.nii").dataobj) > 0
    >>> g = fcd_global(v, m)
    """
    threshold = _check_threshold(threshold)
    block = _check_block(block_size)
    z, coords, shape = _prepare(data, mask)
    n = z.shape[0]
    if block is None:
        block = max(1, (1 << 28) // (8 * max(n, 1)))

    k = np.zeros(n)
    for first in range(0, n, block):
        stop = min(first + block, n)
        r = z @ z[first:stop].T                           # correlations with every voxel
        r[np.arange(first, stop), np.arange(stop - first)] = -np.inf    # not with itself
        k[first:stop] = np.count_nonzero(r > threshold, axis=0)
    return _to_volume(k, coords, shape)


# --------------------------------------------------------------------------
# Local FCD
# --------------------------------------------------------------------------
def fcd_local(data, mask, *, threshold=0.6, connectivity=26, max_steps=None, block_size=None):
    """Local functional connectivity density (lFCD) of every voxel.

    For every voxel inside the mask, the size of its local cluster of
    functionally connected voxels, after Tomasi and Volkow (2010).  The
    cluster of a voxel x0 is grown from x0:

    1. A neighbour of x0 joins the cluster if its time series correlates with
       that of x0 above ``threshold`` (Pearson correlation).
    2. A neighbour of any voxel in the cluster joins it on the same
       condition: its correlation with x0 is above ``threshold``.
    3. Step 2 is repeated until no voxel can be added.

    The result is the number of voxels in the cluster, not counting x0
    itself.

    Parameters
    ----------
    data : array_like, shape (x, y, z, time)
        Preprocessed fMRI data.
    mask : array_like, shape (x, y, z)
        Voxels that are not zero are analysed.  A cluster cannot leave the
        mask.
    threshold : float, default 0.6
        Correlations greater than this count as connections.
    connectivity : {26, 18, 6}, default 26
        Which voxels are neighbours: 26, those that share a face, an edge or
        a corner; 18, a face or an edge; 6, a face only.
    max_steps : int, optional
        Largest number of growth steps, that is, the longest path from x0 to
        a voxel of its cluster.  By default there is no limit.
    block_size : int, optional
        Number of voxels whose clusters are grown at a time.  It affects
        memory and speed, not the result.  By default it is chosen to use
        about 250 MB.

    Returns
    -------
    ndarray, shape (x, y, z)
        The map, zero outside the mask.  A voxel whose series contains nan or
        inf, or is constant, is left out: its value is 0 and it joins no
        cluster.

    Examples
    --------
    >>> import nibabel as nib, numpy as np
    >>> from fcdtoolbox import fcd_local
    >>> v = np.asarray(nib.load("sub01_rest.nii").dataobj)
    >>> m = np.asarray(nib.load("grey_mask.nii").dataobj) > 0
    >>> l = fcd_local(v, m)
    """
    threshold = _check_threshold(threshold)
    block = _check_block(block_size)
    if isinstance(connectivity, bool) or connectivity not in (6, 18, 26):
        raise ValueError("connectivity must be 6, 18 or 26")
    if max_steps is None:
        max_steps = math.inf
    elif isinstance(max_steps, bool) or not isinstance(max_steps, (int, float, np.integer, np.floating)) \
            or not max_steps >= 1 or (math.isfinite(max_steps) and max_steps != int(max_steps)):
        raise ValueError("max_steps must be a positive whole number or None")

    z, coords, shape = _prepare(data, mask)
    n = z.shape[0]
    nbr = _neighbours(shape, coords, int(connectivity))
    nk = nbr.shape[1]
    if block is None:
        block = max(1, (1 << 28) // max(n, 1))

    k = np.zeros(n)
    for first in range(0, n, block):
        seeds = np.arange(first, min(first + block, n))
        nb = seeds.shape[0]

        # tested[s, v] is true once voxel v has been compared with seed s
        tested = np.zeros((nb, n), dtype=bool)
        tested[np.arange(nb), seeds] = True

        # the frontier holds the pairs (seed, voxel) added in the last step
        fs = np.arange(nb)
        fv = seeds.copy()
        count = np.zeros(nb, dtype=np.int64)
        step = 0
        while fs.size and step < max_steps:
            step += 1

            # candidates: neighbours of the frontier, each pair once, not yet tested
            cv = nbr[fv]
            cs = np.broadcast_to(fs[:, None], (fs.shape[0], nk))
            inside = cv >= 0
            pair = np.unique(cs[inside] * n + cv[inside])
            s, v = np.divmod(pair, n)
            new = ~tested[s, v]
            s, v = s[new], v[new]
            if s.size == 0:
                break
            tested[s, v] = True

            # a candidate joins the cluster if it correlates with the seed
            accept = _pair_corr(z, seeds[s], v) > threshold
            fs, fv = s[accept], v[accept]
            count += np.bincount(fs, minlength=nb)
        k[seeds] = count
    return _to_volume(k, coords, shape)


# --------------------------------------------------------------------------
# NIfTI files
# --------------------------------------------------------------------------
def fcd_nifti(boldfile, maskfile, outprefix, *, threshold=0.6, connectivity=26, max_steps=None,
              normalize=False):
    """Local and global FCD maps of a 4-D NIfTI file.

    Writes two images on the grid of ``boldfile``, in single precision and
    with zero outside the mask::

        outprefix_lfcd.nii     local FCD   (fcd_local)
        outprefix_gfcd.nii     global FCD  (fcd_global)

    The two files must describe the same voxel grid, but they may store its
    axes in a different order or direction (for example left-to-right against
    right-to-left): the mask is matched to the data through the orientation in
    the two headers.  If the grids differ in any other way, resample the mask
    first.

    Parameters
    ----------
    boldfile : str
        Preprocessed 4-D resting-state image (x, y, z, time).
    maskfile : str
        3-D image of the same brain space; voxels greater than zero are
        analysed.
    outprefix : str
        Start of the names of the two files that are written.
    threshold, connectivity, max_steps
        Passed on to :func:`fcd_local`; ``threshold`` also to
        :func:`fcd_global`.
    normalize : bool, default False
        With ``True`` each map is divided by its mean over the mask before it
        is written, as in the laboratory's studies.

    Returns
    -------
    l, g : ndarray
        The two maps as they were written.

    Notes
    -----
    Long-range FCD is the difference of the two maps, ``g - l``, taken before
    any normalisation.  This function needs the nibabel package;
    :func:`fcd_local` and :func:`fcd_global` need only NumPy.

    Examples
    --------
    >>> from fcdtoolbox import fcd_nifti
    >>> l, g = fcd_nifti("sub01_rest.nii", "grey_mask.nii", "sub01")
    """
    if not isinstance(normalize, (bool, np.bool_)):
        raise ValueError("normalize must be True or False")
    try:
        import nibabel as nib
    except ImportError:
        raise ImportError("fcd_nifti needs nibabel: pip install nibabel") from None

    maskimg = nib.load(maskfile)
    mask = np.asarray(maskimg.dataobj)
    if mask.ndim == 4 and mask.shape[3] == 1:
        mask = mask[..., 0]
    boldimg = nib.load(boldfile)
    data = np.asarray(boldimg.dataobj)
    if data.ndim != 4 or mask.ndim != 3:
        raise ValueError("boldfile must be a 4-D image and maskfile a 3-D image")
    # the two files may store their axes in a different order or direction
    mask = _mask_on_grid(mask > 0, maskimg.affine, data.shape[:3], boldimg.affine)
    if not mask.any():
        raise ValueError("no voxel of maskfile lies inside boldfile")

    l = fcd_local(data, mask, threshold=threshold, connectivity=connectivity, max_steps=max_steps)
    g = fcd_global(data, mask, threshold=threshold)
    if normalize:
        with np.errstate(divide="ignore", invalid="ignore"):
            l = l / l[mask].mean()
            g = g / g[mask].mean()
    l = l.astype(np.float32)
    g = g.astype(np.float32)

    for name, values, text in (("lfcd", l, f"lFCD r>{threshold:.2f} conn {connectivity}"),
                               ("gfcd", g, f"gFCD r>{threshold:.2f}")):
        header = boldimg.header.copy()                    # the maps are on the grid of the data
        header.set_data_dtype(np.float32)
        header.set_slope_inter(1, 0)
        header["descrip"] = f"{text}, FCD toolbox {__version__}".encode("ascii")[:79]
        nib.save(nib.Nifti1Image(values, boldimg.affine, header), f"{outprefix}_{name}.nii")
    return l, g
