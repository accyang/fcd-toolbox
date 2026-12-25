"""Local and global FCD of a simulated volume.

The script simulates a 20 x 20 x 12 volume of noise that holds two
"networks".  Network A has two parts that lie far apart and share one signal;
network B is a single small region with a signal of its own.

Local FCD counts the connected voxels that can be reached from a voxel through
neighbours, so a voxel of network A sees only its own part.  Global FCD counts
connected voxels anywhere, so it sees both parts.  For network B the two are
equal.  The difference between global and local FCD is the long-range FCD.

    python demo_fcd.py

FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.
"""

import os
import sys

import numpy as np

try:
    from fcdtoolbox import fcd_global, fcd_local
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from fcdtoolbox import fcd_global, fcd_local


def main():
    rng = np.random.default_rng(1)
    shape = (20, 20, 12)
    nt = 150
    x, y, z = np.meshgrid(*(np.arange(1, n + 1) for n in shape), indexing="ij")
    part_a1 = (x - 6) ** 2 + (y - 6) ** 2 + (z - 6) ** 2 <= 9
    part_a2 = (x - 15) ** 2 + (y - 15) ** 2 + (z - 6) ** 2 <= 9
    region_b = (x - 15) ** 2 + (y - 6) ** 2 + (z - 6) ** 2 <= 4

    signal_a = rng.standard_normal(nt)
    signal_b = rng.standard_normal(nt)
    v = rng.standard_normal(shape + (nt,))             # noise in every voxel
    v[part_a1 | part_a2] += 2.5 * signal_a
    v[region_b] += 2.5 * signal_b
    mask = np.ones(shape, dtype=bool)

    loc = fcd_local(v, mask)
    glo = fcd_global(v, mask)

    print(f"Voxels: network A, part 1: {part_a1.sum()}; part 2: {part_a2.sum()}; network B: {region_b.sum()}\n")
    print(f"{'voxel':28s} {'local FCD':>10s} {'global FCD':>11s} {'long-range':>11s}")
    where = [("centre of A, part 1", (5, 5, 5)), ("centre of A, part 2", (14, 14, 5)),
             ("centre of B", (14, 5, 5)), ("outside the networks", (9, 9, 2))]
    for name, p in where:
        print(f"{name:28s} {int(loc[p]):10d} {int(glo[p]):11d} {int(glo[p] - loc[p]):11d}")


if __name__ == "__main__":
    main()
