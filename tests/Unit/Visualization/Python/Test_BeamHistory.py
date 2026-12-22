# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamDirections as directions
from spectre.Visualization import BeamHermite as hermite
from spectre.Visualization import BeamNeighbors as neighbors
from spectre.Visualization import BeamRepair as repair


class TestBeamHistory(unittest.TestCase):
    def test_fold_pair(self):
        x = np.array([-0.1, -0.08 / np.sqrt(3), 0, 0.08 / np.sqrt(3), 0.1])
        n, jac = hermite.analytic("double", np.c_[x, x * 0 + 0.2])
        area = np.sum(n * np.cross(jac[:, :, 0], jac[:, :, 1]), axis=1)
        u = x**3 - 0.08**2 * x
        npt.assert_allclose(
            area, (3 * x**2 - 0.08**2) / (1.04 + u**2) ** 1.5, atol=1e-17
        )
        eps = 2.0**-16
        for sign in (-1, 1):
            # (t-1/2)^2 +/- eps^2 in power and Bernstein form.
            a = np.array([0.25 + sign * eps**2, -1, 1], dtype=hermite.LD)
            b = np.array([a[0], a[0] - 0.5, a[0]])
            roots = hermite.isolate(a, b, 1)
            if sign > 0:
                self.assertEqual(roots, [])
            else:
                self.assertEqual([r[2] for r in roots], ["simple"] * 2)
                for root, exact in zip(roots, [0.5 - eps, 0.5 + eps]):
                    self.assertAlmostEqual(
                        sum(root[:2]) / 2, exact, delta=3e-12
                    )

    def test_visibility(self):
        rays = np.full((1, 4, 3), np.nan)
        rays[0, :2] = np.eye(3)[:2]
        w = np.array([1, 3, 2, 4])
        flux = neighbors._beam_flux(w, rays, [5], np.ones_like)
        npt.assert_allclose(flux, [[2, 2, 2]])
        bins = neighbors.binned_node_errors(
            [0, 1, 1, np.nan],
            w / 10,
            [1, 3, np.nan, np.nan],
            [True, True, False, False],
            [False, False, True, False],
            [False, False, False, True],
            [0, 1, 2],
        )
        self.assertEqual([b["Nodes"] for b in bins], [3, 0, 1])
        self.assertAlmostEqual(bins[0]["Angle"]["RMS"], np.sqrt(7))
        self.assertAlmostEqual(bins[0]["WeightFractionSum"], 0.6)
        self.assertAlmostEqual(bins[0]["DisagreementWeightSum"], 0.2)
        self.assertAlmostEqual(bins[-1]["UnknownVisibilityWeightSum"], 0.4)

    def test_distinct_draws(self):
        u = np.arange(18).reshape(2, 3, 3)
        z = u[:, ::-1] ** 2
        expected = (
            sum(
                (u[:, i] * z[:, j]).sum(axis=1)
                for i in range(3)
                for j in range(3)
                if i != j
            )
            / 6
        )
        npt.assert_allclose(directions.paired_cross(u, z), expected)

    def test_placement(self):
        keys = np.array([[-2, 0], [0, 0], [2, 0]])
        # Each radius 1/4 reaches just one candidate, so the entire
        # contribution of that node disappears when it is selected.
        for weights in ([2, 1, 4], [5, 3, 1]):
            order = np.argsort(-np.array(weights))
            result = repair.greedy_placement(
                keys[::-1], keys / 6, weights, [1 / 16] * 3, 4, chunk_size=1
            )
            npt.assert_array_equal(result.prefix(2), keys[order[:2]])
            npt.assert_array_equal(result.keys, keys[order])
            npt.assert_allclose(result.gains, np.array(weights)[order] / 16)
            self.assertEqual(result.proxy[-1], 0)
            self.assertEqual(result.achieved(4), 3)
            self.assertTrue(result.saturated)


if __name__ == "__main__":
    unittest.main()
