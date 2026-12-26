# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np

from spectre.RayTracer import SphericalCorrection as sc


class TestSphericalCorrection(unittest.TestCase):
    def test_maps(self):
        x, y, z = np.eye(3)
        axes = np.stack([y, z])
        for t in [0.0, 1.0e-12, 0.4]:
            delta = sc.variation(x, x * np.cos(t) + z * np.sin(t), axes, axes)
            np.testing.assert_allclose(delta, t * z, atol=1.0e-15)
        for t in [0.0, 1.0e-12, 0.4, 2 * np.pi, 9 * np.pi]:
            np.testing.assert_allclose(
                sc.exponential(x, t * y),
                x * np.cos(t) + y * np.sin(t),
                atol=1.0e-14,
            )
        with self.assertRaises(ValueError):
            sc.exponential(x, x)
        with self.assertRaises(ValueError):
            sc.variation(x, -x, axes, axes)

    def test_neighbors(self):
        n = sc.neighbors(8, 4)
        np.testing.assert_array_equal(n[0], [7, 1, 4, 8])
        np.testing.assert_array_equal(n[-1], [30, 24, 23, 27])
        with self.assertRaises(ValueError):
            sc.neighbors(5, 3)

    def test_prefix(self):
        self.assertEqual(sc.affordable([3, 8, 1], 4), 1)
        self.assertEqual(sc.affordable([3, 8, 1], 11), 2)
        self.assertEqual(sc.affordable([0, 0], 0), 2)
        with self.assertRaises(ValueError):
            sc.affordable([-1], 0)
        with self.assertRaises(OverflowError):
            sc.affordable(np.array([2**64 - 1, 2], dtype=np.uint64), 1)


if __name__ == "__main__":
    unittest.main()
