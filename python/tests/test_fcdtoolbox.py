"""Self-test of the fcdtoolbox package (Python).

Run from the ``python`` folder with either

    python -m unittest discover -s tests -v
    python -m pytest tests

The expected values in ``testdata/reference.json`` were computed pair by pair
and voxel by voxel from the definitions (see that file).
"""

import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import fcdtoolbox as fcd
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    import fcdtoolbox as fcd

try:
    import nibabel as nib
except ImportError:
    nib = None

TESTDATA = os.path.join(HERE, "..", "..", "testdata")

A = np.array([1, -1, 1, -1, 1, -1, 1, -1], dtype=float)     # a and b are uncorrelated,
B = np.array([1, 1, -1, -1, 1, 1, -1, -1], dtype=float)     # c correlates 0.707 with both
C = A + B
D = np.array([1, 1, 1, 1, -1, -1, -1, -1], dtype=float)     # uncorrelated with a, b and c


def line_volume(series, other=D):
    """A 7 x 3 x 3 volume.

    The seven voxels of the middle line carry the given series, each with its
    own level and size; all other voxels carry ``other`` and are outside the
    mask.
    """
    v = np.empty((7, 3, 3, other.size))
    v[...] = 20 + other
    m = np.zeros((7, 3, 3), dtype=bool)
    for x in range(7):
        v[x, 1, 1, :] = 100 * (x + 1) + (2 + x) * series[x]
        m[x, 1, 1] = True
    return v, m


def on_line(x):
    return [int(value) for value in x[:, 1, 1]]


def lcg(n):
    """Reproducible uniform numbers in (0, 1): the same sequence in MATLAB and Python."""
    u = np.empty(n)
    state = 12345
    for i in range(n):
        state = (16807 * state) % 2147483647
        u[i] = state / 2147483647
    return u


def simulated_volume():
    """A simulated 10 x 11 x 9 volume with 60 time points.

    Built from whole numbers so that MATLAB and Python start from identical
    values: three sources that fade with distance, plus noise.
    """
    shape = (10, 11, 9)
    nt = 60
    nvox = shape[0] * shape[1] * shape[2]
    u = lcg(3 * nt + nvox * nt) - 0.5
    s = u[:3 * nt].reshape((nt, 3), order="F")
    e = u[3 * nt:].reshape(shape + (nt,), order="F")
    x, y, z = np.meshgrid(np.arange(1, shape[0] + 1), np.arange(1, shape[1] + 1),
                          np.arange(1, shape[2] + 1), indexing="ij")
    centre = [(3, 3, 3), (7, 8, 6), (5, 6, 2)]
    v = 0.35 * e
    for k in range(3):
        w = 1 / (1 + ((x - centre[k][0]) ** 2 + (y - centre[k][1]) ** 2 + (z - centre[k][2]) ** 2) / 4)
        for t in range(nt):
            v[:, :, :, t] = v[:, :, :, t] + w * s[t, k]
    v = np.floor(1000 * v + 0.5)
    m = (2 * x - 11) ** 2 * 6400 + (2 * y - 12) ** 2 * 5184 + (2 * z - 10) ** 2 * 8100 <= 518400
    m[4, 5, :] = False                       # a hole through the middle
    v[3, 3, 3, :] = 7                        # a constant series inside the mask
    v[5, 6, 4, 9] = np.nan                   # a series with a missing value
    return v, m


def _valid(v, m):
    x = v.reshape(-1, v.shape[3])
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(x).all(axis=1) & (np.nanmax(x, axis=1) > np.nanmin(x, axis=1))
    return m & ok.reshape(m.shape)


def brute_global(v, m, threshold):
    """Global FCD from the full correlation matrix of numpy.corrcoef."""
    valid = _valid(v, m)
    r = np.corrcoef(v[valid])
    out = np.zeros(m.shape)
    out[valid] = (r > threshold).sum(axis=1) - 1          # without the voxel itself
    return out


def brute_local(v, m, threshold, connectivity, max_steps):
    """Local FCD grown one voxel at a time, straight from the definition."""
    valid = _valid(v, m)
    shape = m.shape
    r = np.corrcoef(v[valid])                             # every pair of voxels
    row = np.full(shape, -1)
    row[valid] = np.arange(int(valid.sum()))
    out = np.zeros(shape)
    most = {6: 1, 18: 2, 26: 3}[connectivity]
    for seed in zip(*np.nonzero(valid)):
        member = {seed}
        frontier = [seed]
        step = 0
        while frontier and step < max_steps:
            step += 1
            added = []
            for f in frontier:
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            shared = (dx != 0) + (dy != 0) + (dz != 0)
                            if shared == 0 or shared > most:
                                continue
                            p = (f[0] + dx, f[1] + dy, f[2] + dz)
                            if min(p) < 0 or p[0] >= shape[0] or p[1] >= shape[1] or p[2] >= shape[2]:
                                continue
                            if not valid[p] or p in member:
                                continue
                            if r[row[seed], row[p]] > threshold:
                                member.add(p)
                                added.append(p)
            frontier = added
        out[seed] = len(member) - 1
    return out


class KnownCorrelations(unittest.TestCase):
    def test_line_of_voxels(self):
        v, m = line_volume([A, A, C, B, B, A, A])
        self.assertEqual(on_line(fcd.fcd_local(v, m)), [2, 2, 6, 2, 2, 1, 1])
        self.assertEqual(on_line(fcd.fcd_global(v, m)), [4, 4, 6, 2, 2, 4, 4])
        # a higher threshold separates c from a and b
        self.assertEqual(on_line(fcd.fcd_local(v, m, threshold=0.8)), [1, 1, 0, 1, 1, 1, 1])
        self.assertEqual(on_line(fcd.fcd_global(v, m, threshold=0.8)), [3, 3, 0, 1, 1, 3, 3])
        # a negative correlation is not a connection
        v, m = line_volume([A, -A, A, -A, A, A, -A])
        self.assertEqual(on_line(fcd.fcd_local(v, m)), [0, 0, 0, 0, 1, 1, 0])
        self.assertEqual(on_line(fcd.fcd_global(v, m)), [3, 2, 3, 2, 3, 3, 2])
        # the output has the shape of the mask, is zero outside it and is float64
        out = fcd.fcd_local(v, m)
        self.assertEqual(out.shape, m.shape)
        self.assertEqual(out.dtype, np.float64)
        self.assertTrue(np.all(out[~m] == 0))
        np.testing.assert_array_equal(fcd.fcd_local(v.astype(np.float32), m), out)
        np.testing.assert_array_equal(fcd.fcd_local(v, m.astype(float) * 3), out)
        np.testing.assert_array_equal(fcd.fcd_local(v, m[..., None]), out)      # a mask stored as one volume

    def test_neighbours_by_face_edge_and_corner(self):
        v = np.empty((3, 3, 3, 8))
        v[...] = 50 + 2 * D
        points = [(0, 0, 0), (1, 1, 0), (2, 2, 1)]          # the first two share an edge, the last two a corner
        for i, p in enumerate(points):
            v[p] = 10 * (i + 1) + 3 * A
        m = np.ones((3, 3, 3), dtype=bool)

        def pick(x):
            return [int(x[p]) for p in points]

        self.assertEqual(pick(fcd.fcd_local(v, m, connectivity=6)), [0, 0, 0])
        self.assertEqual(pick(fcd.fcd_local(v, m, connectivity=18)), [1, 1, 0])
        self.assertEqual(pick(fcd.fcd_local(v, m, connectivity=26)), [2, 2, 2])
        self.assertEqual(pick(fcd.fcd_local(v, m)), [2, 2, 2])
        g = fcd.fcd_global(v, m)
        self.assertEqual(pick(g), [2, 2, 2])
        self.assertEqual((g[1, 0, 0], g.max()), (23, 23))    # the other 24 voxels share one series

    def test_growth_steps_mask_and_invalid_series(self):
        v, m = line_volume([A, A, A, A, A, A, D])
        self.assertEqual(on_line(fcd.fcd_local(v, m)), [5, 5, 5, 5, 5, 5, 0])
        self.assertEqual(on_line(fcd.fcd_local(v, m, max_steps=1)), [1, 2, 2, 2, 2, 1, 0])
        self.assertEqual(on_line(fcd.fcd_local(v, m, max_steps=2)), [2, 3, 4, 4, 3, 2, 0])
        self.assertEqual(on_line(fcd.fcd_local(v, m, max_steps=5)), [5, 5, 5, 5, 5, 5, 0])
        v, m = line_volume([A] * 7)
        m[3, 1, 1] = False                       # a cluster cannot cross a gap in the mask
        self.assertEqual(on_line(fcd.fcd_local(v, m)), [2, 2, 2, 0, 2, 2, 2])
        self.assertEqual(on_line(fcd.fcd_global(v, m)), [5, 5, 5, 0, 5, 5, 5])
        v, m = line_volume([A] * 7)
        v[2, 1, 1, :] = 7                        # a constant series
        v[5, 1, 1, 4] = np.nan                   # a series with a missing value
        self.assertEqual(on_line(fcd.fcd_local(v, m)), [1, 1, 0, 1, 1, 0, 0])
        self.assertEqual(on_line(fcd.fcd_global(v, m)), [4, 4, 0, 4, 4, 0, 4])
        v[5, 1, 1, 4] = np.inf
        self.assertEqual(on_line(fcd.fcd_global(v, m)), [4, 4, 0, 4, 4, 0, 4])


class SimulatedVolume(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.v, cls.m = simulated_volume()
        with open(os.path.join(TESTDATA, "reference.json"), encoding="utf-8") as f:
            cls.ref = json.load(f)

    def test_against_the_definitions_and_the_stored_values(self):
        v, m, ref = self.v, self.m, self.ref
        self.assertEqual(list(m.shape), ref["size"])
        self.assertEqual(int(m.sum()), ref["voxels"])
        self.assertEqual(len(ref["cases"]), 9)
        order = np.flatnonzero(m.ravel(order="F"))           # the order of the stored values
        for case in ref["cases"]:
            with self.subTest(**{k: case[k] for k in ("map", "threshold", "connectivity", "max_steps")}):
                steps = case["max_steps"] or None
                if case["map"] == "local":
                    got = fcd.fcd_local(v, m, threshold=case["threshold"], connectivity=case["connectivity"],
                                        max_steps=steps)
                    want = brute_local(v, m, case["threshold"], case["connectivity"], steps or float("inf"))
                else:
                    got = fcd.fcd_global(v, m, threshold=case["threshold"])
                    want = brute_global(v, m, case["threshold"])
                np.testing.assert_array_equal(got, want)
                np.testing.assert_array_equal(got.ravel(order="F")[order], np.array(case["values"], dtype=float))

    def test_block_size_does_not_change_the_result(self):
        v, m = self.v, self.m
        loc = fcd.fcd_local(v, m)
        glo = fcd.fcd_global(v, m)
        for block in (1, 37):
            np.testing.assert_array_equal(fcd.fcd_local(v, m, block_size=block), loc)
            np.testing.assert_array_equal(fcd.fcd_global(v, m, block_size=block), glo)
        self.assertTrue(np.all(loc <= glo))                  # local FCD is never above global FCD
        l6 = fcd.fcd_local(v, m, connectivity=6)
        l18 = fcd.fcd_local(v, m, connectivity=18)
        self.assertTrue(np.all(l6 <= l18) and np.all(l18 <= loc) and np.any(l6 < loc))

    @unittest.skipIf(nib is None, "nibabel is not installed")
    def test_nifti_files_whose_axes_are_stored_differently(self):
        v, m = self.v, self.m
        loc = fcd.fcd_local(v, m).astype(np.float32)
        glo = fcd.fcd_global(v, m).astype(np.float32)
        a = np.array([[3, 0, 0, -30], [0, 3, 0, -40], [0, 0, 3, -20], [0, 0, 0, 1]], dtype=float)
        with tempfile.TemporaryDirectory() as tmp:
            def path(name):
                return os.path.join(tmp, name)

            nib.save(nib.Nifti1Image(v.astype(np.float32), a), path("bold.nii"))
            nib.save(nib.Nifti1Image(m.astype(np.uint8), a), path("mask.nii"))
            l1, g1 = fcd.fcd_nifti(path("bold.nii"), path("mask.nii"), path("same"))
            np.testing.assert_array_equal(l1, loc)
            np.testing.assert_array_equal(g1, glo)
            written = nib.load(path("same_lfcd.nii"))
            np.testing.assert_array_equal(np.asarray(written.dataobj), loc)
            np.testing.assert_array_equal(np.asarray(nib.load(path("same_gfcd.nii")).dataobj), glo)
            self.assertEqual(written.get_data_dtype(), np.float32)
            np.testing.assert_allclose(written.affine, a)

            # the same mask stored right-to-left, and with two axes exchanged
            flip = a @ np.array([[-1, 0, 0, m.shape[0] - 1], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=float)
            nib.save(nib.Nifti1Image(m[::-1].astype(np.uint8), flip), path("mask_flip.nii"))
            perm = a @ np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=float)
            nib.save(nib.Nifti1Image(np.transpose(m, (1, 0, 2)).astype(np.uint8), perm), path("mask_perm.nii"))
            l2, _ = fcd.fcd_nifti(path("bold.nii"), path("mask_flip.nii"), path("flip"))
            l3, _ = fcd.fcd_nifti(path("bold.nii"), path("mask_perm.nii"), path("perm"))
            np.testing.assert_array_equal(l2, loc)
            np.testing.assert_array_equal(l3, loc)
            np.testing.assert_allclose(nib.load(path("flip_lfcd.nii")).affine, a)

            # normalised maps have a mean of 1 over the mask
            l4, g4 = fcd.fcd_nifti(path("bold.nii"), path("mask.nii"), path("norm"), normalize=True)
            self.assertAlmostEqual(float(l4[m].mean()), 1.0, places=5)
            self.assertAlmostEqual(float(g4[m].mean()), 1.0, places=5)

            # a mask with another voxel size is refused
            nib.save(nib.Nifti1Image(m.astype(np.uint8), np.diag([2.0, 2.0, 2.0, 1.0])), path("mask_2mm.nii"))
            with self.assertRaises(ValueError):
                fcd.fcd_nifti(path("bold.nii"), path("mask_2mm.nii"), path("x"))


class InputChecking(unittest.TestCase):
    def test_invalid_input_is_rejected(self):
        v, m = line_volume([A] * 7)
        bad_calls = [
            lambda: fcd.fcd_local(v[..., 0], m),
            lambda: fcd.fcd_local(v, m[:-1]),
            lambda: fcd.fcd_local(v[..., :2], m),
            lambda: fcd.fcd_local(v, np.zeros_like(m)),
            lambda: fcd.fcd_local("abc", m),
            lambda: fcd.fcd_global(v, [m.tolist()] * 2),
            lambda: fcd.fcd_global(v + 1j, m),
            lambda: fcd.fcd_local(v, m, threshold=1),
            lambda: fcd.fcd_local(v, m, threshold=[0.5, 0.6]),
            lambda: fcd.fcd_local(v, m, connectivity=7),
            lambda: fcd.fcd_local(v, m, max_steps=0),
            lambda: fcd.fcd_local(v, m, max_steps=2.5),
            lambda: fcd.fcd_local(v, m, treshold=0.6),
            lambda: fcd.fcd_global(v, m, connectivity=6),
            lambda: fcd.fcd_global(v, m, block_size=0),
        ]
        for i, call in enumerate(bad_calls):
            with self.subTest(call=i):
                with self.assertRaises((ValueError, TypeError)):
                    call()


if __name__ == "__main__":
    unittest.main(verbosity=2)
