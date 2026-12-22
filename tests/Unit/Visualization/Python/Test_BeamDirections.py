# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamDirections as directions


class TestBeamDirections(unittest.TestCase):
    def test_ties(self):
        order = np.array([[4, 7, 9]])
        dist = np.ones_like(order)
        ray = np.array([[3, 8, 8]])
        sample = np.array([[0, 5, 2]])
        # At equal distance prefer the parent and then the lower sample ID.
        self.assertEqual(directions.nearest(order, dist, ray, sample, 8)[0], 9)
        extent = np.array([[1.0, 2.0, 3.0]])
        self.assertEqual(
            directions.nearest(order, dist, ray, sample, 8, extent)[0], 4
        )
        u = np.eye(3)
        npt.assert_allclose(directions.angle(u, -u), np.pi)
        npt.assert_equal(
            directions.hybrid(np.array([0, 1]), np.array([1, 1])), [True, False]
        )

    def test_cross(self):
        u = np.arange(8.0).reshape(1, 8, 1)
        z = np.ones_like(u)
        # With a constant second field each draw appears equally often.
        npt.assert_equal(directions.paired_cross(u, z), [3.5])
        npt.assert_allclose(directions.pseudo(u, z), [np.arange(8.0)])
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            directions.light(np.array([True]), np.full((1, 3), np.nan))

    def test_support(self):
        mask = np.array([[[True, False]], [[True, True]], [[False, False]]])
        result = directions.support_fields(
            mask, np.full(mask.shape, 0.25), np.array([4, 5, 6])
        )
        self.assertEqual(result, dict(count=3, mass=0.75, parents=2, blocks=1))


if __name__ == "__main__":
    unittest.main()
