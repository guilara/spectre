# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose, assert_equal
from Test_BeamCalibration import namespace_features

from spectre.Visualization import BeamHoldout as h


class TestBeamHoldout(unittest.TestCase):
    def test_census_noise(self):
        # A census removes spatial variance, never integration noise.
        y = np.array([[1.0, 3.0], [4.0, 8.0]])
        assert_allclose(h.variance([(2, y)], 2), [4.0, 1.25, 1.25])
        with self.assertRaisesRegex(ValueError, "Empty domain"):
            h.variance([], 0)
        with self.assertRaisesRegex(ValueError, "Invalid stratum"):
            h.variance([(2, y[:1])], 2)

    def test_history(self):
        centers = np.array([[10.0, 20.0], [20.0, 30.0]])
        assert_equal(h.reflect(h.reflect(centers)), centers)
        mapped, r = h.project(np.array([[21.0, 41.0]]), (256, 192))
        assert_equal(mapped, [[10.25, 20.25]])
        self.assertEqual(r, 1.0)
        assert_equal(
            h.disks(mapped + [[3.0, 0.0], [3.0001, 0.0]], mapped, r)[1],
            [True, False],
        )
        data = pd.DataFrame(dict(masked=h.IDS == 20))
        targets = pd.DataFrame(
            dict(x=[0.0, 0.0], y=[0.0, 0.0], radius=[2.0, 2.0])
        )
        h.ledger(data, targets, [17])
        assert_equal(
            data.eligible[[0, 4, 5, 17, 20, 95 * 128 + 4]].to_numpy(),
            [False, False, True, False, False, False],
        )
        self.assertEqual(data.historical.sum(), 1)
        self.assertEqual(data.mirror.sum(), 1)
        g = h.gate(data.targetedOnly, h.IDS == 4, h.IDS == 6)
        self.assertEqual(g["emptySelectors"], ["E"])
        self.assertEqual(g["matchedCostUpperBound"], 0)
        with self.assertRaises(AssertionError):
            h.camera({"Frame": 1}, {"Frame": 0})

    def test_thresholds(self):
        for rule in h.r.RULES.values():
            x = rule.thresholds[0]
            y = np.nextafter(x, np.inf)
            f = rule.fraction
            feat = namespace_features(
                [[f, 1 - f], [0.5, 0.5]],
                **{rule.kind: np.array([[y, x], [np.nan, y]])},
            )
            assert_equal(h.cal.parent_selection(rule, feat), [False, True])
        with h.d.offline(), self.assertRaises(AssertionError):
            h.d.rt.trace_reference_rays()
        with h.d.offline(), self.assertRaises(AssertionError):
            h.d.rt.trace_beams()

    def test_draw(self):
        self.assertEqual(
            h.units([1, 95 * 128 + 1, 3]), {1: [1, 95 * 128 + 1], 3: [3]}
        )
        groups = {(0, 0): [5], (4, 2): list(range(10, 110))}
        out = h.draw(groups)
        self.assertEqual(out[(0, 0)][1], 1.0)
        self.assertEqual(out[(4, 2)][1], 0.63)
        self.assertEqual(len(set(out[(4, 2)][0])), 63)
        assert_equal(
            out[(4, 2)][0],
            h.draw({k: v[::-1] for k, v in groups.items()})[(4, 2)][0],
        )
        self.assertEqual(h.draw({(2, 0): [1, 3]})[(2, 0)][1], 1.0)
        keys = np.array([[0, 0], [1, 0], [2, 0]])

        def digest():
            placement = h.r.greedy_placement(
                keys, [[0.0, 0.0]], [1.0], [1.0], 66
            )
            self.assertTrue(placement.saturated)
            assert_equal(placement.keys, [[0, 0]])
            return h.r._sha256_json(placement.keys.tolist())

        before = digest()
        h.draw(groups, seed=111)
        h.offsets(0, 1, 2)
        self.assertEqual(before, digest())

    def test_design(self):
        # 2 of 4 units with values 1,3 and a singleton census with mean 2.
        x = np.repeat([[1.0], [3.0]], 8, axis=1)
        y = np.array([[1.0, 3.0]])
        assert_allclose(h.variance([(4, x), (1, y)], 5), [2.0, 9 / 25, 1 / 25])
        assert_allclose(h.variance([(1, y)], 1), [2, 1, 1])
        with self.assertRaises(ValueError):
            h.variance([(2, y)], 2)
        # Fresh two-stage draws. Exact spatial variance is (1-2/4)*5/3/2,
        # integration variance is 1/(8*2).
        rng = np.random.default_rng(210)
        population = np.arange(4.0)
        samples = [
            h.variance(
                [
                    (
                        4,
                        rng.choice(population, 2, replace=False)[:, None]
                        + rng.normal(size=(2, 8)),
                    )
                ],
                4,
            )
            for _ in range(5000)
        ]
        mean, var, noise = np.array(samples).T
        truth = 5 / 12 + 1 / 16
        assert_allclose(
            [mean.mean(), mean.var(), var.mean(), noise.mean()],
            [1.5, truth, truth, 1 / 16],
            atol=0.025,
        )
        assert_allclose(h.variance([(4, x - x)], 4), [0, 0, 0])

    def test_points_and_bounds(self):
        assert_equal(h.bounds(1, 0, 0), (1, 1))
        assert_equal(h.bounds(0, 0, -1), (0, 0))
        assert_equal(h.bounds(1, 0, -1), (-1, 1))
        assert_equal(h.bounds(-1, 1, 0), (-1, 0))
        reference = h.offsets(0, 0, 3)
        assert_equal(reference, h.offsets(0, 0, 3))
        self.assertEqual(reference.shape, (512, 2))
        self.assertEqual((reference[:, 0] > 0).mean(), 0.5)
        self.assertLess(np.linalg.norm(reference, axis=1).max(), 2.0)
        self.assertFalse(np.array_equal(h.offsets(1, 0, 3), h.offsets(2, 0, 3)))
        for j, p in [(0, 4), (1, 3)]:
            self.assertFalse(np.array_equal(reference, h.offsets(0, j, p)))


if __name__ == "__main__":
    unittest.main()
