# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Synthetic diagnostics, including offline calibration regressions."""

import unittest
from contextlib import ExitStack
from unittest.mock import patch

import numpy as np
import Test_BeamCalibration as calibration
from numpy.testing import assert_allclose, assert_equal

from spectre.Visualization import BeamMissedSky as m


class TestMissedSky(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(m.c.d.offline())

    def test_cells(self):
        a, b, r = np.indices((2, 2, 2)).reshape(3, 8)
        code = m.cells(a, b, r)
        assert_equal(code, np.arange(8))
        assert_equal(m.cells(-1, b, r), -1)
        assert_equal(m.bounds(0, 1, -1), [-1, 1])
        d = m.indicators(
            {f"{i:03b}": code == i for i in range(8)}, np.ones(8, bool)
        )
        assert_equal(d["J1"], code == 5)
        assert_equal(d["Z0"], code == 1)
        assert_equal(d["finalCapture"], (b == 0) & (r == 1))
        assert_equal(d["gain"], abs(a - r) - abs(b - r))
        vals = {
            k: m.Estimate(v, np.zeros(8))
            for k, v in zip(
                "A0 A1 C0 C1 J0 J1 G0 G1".split(), [20, 40, 2, 20, 1, 3, 1, 17]
            )
        }
        dec = m.decompose(vals)
        assert_allclose([dec[k].value for k in dec], [6, 12, -2, 16])
        self.assertTrue(np.isnan((vals["A0"] / m.Estimate(0, 0)).value))

    def test_prefix(self):
        score = np.array([2.0, 1.0, 1.0, np.nan])
        weight = np.array([5, 1, 1, 93])

        def run(order):
            return m.prefixes(score[order], np.ones(4, bool), weight[order])

        result = run(np.arange(4))
        assert_equal(result[:, 0], [-1, 1, 2])
        assert_equal(result[:, 1], [0, 2, 7])
        assert_equal(result[:, 2], 100)
        assert_equal(run([3, 2, 0, 1]), result)
        d = m.features(np.array([0.0, np.nan, 3]), np.array([0.0, 1.0, 3.0]))
        self.assertTrue(np.isnan(d[2, 0]))
        assert_equal(d[:, 1], [1, np.nan, np.nan])
        assert_equal(
            d,
            np.hstack(
                [
                    m.features(np.array([x]), np.array([y]))
                    for x, y in [(0.0, 0.0), (np.nan, 1.0), (3.0, 3.0)]
                ]
            ),
        )
        assert_equal(m.regions(np.array([0, 4, 5]), np.array([0])), [1, 2, 3])

    def test_design(self):
        g = dict(
            pop=np.arange(9),
            ids=np.array([0, 2, 4]),
            weight=np.array([[4], [4], [1]]),
        )
        sample = dict(
            strata=[
                dict(Nh=8, nh=2, chosen=[0, 1]),
                dict(Nh=1, nh=1, chosen=[2]),
            ]
        )
        design = m.Design(g, sample)
        x = np.zeros((3, 8))
        x[0] = 1
        x[2] = np.arange(8)
        a = design.measure(x, 9)
        self.assertEqual(a.value, 7.5 / 9)
        assert_allclose(design.stats(a)["se"] ** 2, (12 + 6 / 8) / 81)
        self.assertEqual(design.stats(a / a)["se"], 0)
        self.assertEqual(design.stats(a - a)["se"], 0)
        # Removing the sole high block and doubling the other removes 4/9.
        remaining = x.copy()
        remaining[0] = remaining[1]
        assert_allclose(a.value - design.measure(remaining, 9).value, 4 / 9)

    def test_frozen_sets(self):
        ids = np.arange(3)
        lab = np.zeros((5, 3, 8, 20), np.int8)
        g = dict(
            ids=ids,
            weight=np.ones((3, 8), int),
            labels=lab,
            scores=np.arange(1440, dtype=float).reshape(3, 3, 8, 20),
        )
        before = m.digest(dict(**g, cuts=m.cutoffs(g)))
        for val in (0, 1, -1):
            ref = np.full((3, 8, 20), val)
            flags = m.masks(g, ref)["E66"]
            assert_equal(flags["unknown"], val < 0)
            self.assertEqual(before, m.digest(dict(**g, cuts=m.cutoffs(g))))
        design = m.Design(dict(ids=ids, pop=ids))
        x = np.arange(24).reshape(3, 8)
        total = sum(
            design.measure(x * (ids == k)[:, None], 1).value / 3 for k in ids
        )
        assert_allclose(total, design.measure(x, 3).value)

    def test_identity(self):
        g = dict(
            ids=np.arange(126),
            xy=np.zeros((126, 8, 512, 2)),
            fingerprint=np.array("60"),
        )
        s = dict(fingerprint="60", parents=list(range(126)))
        m.support("60_16", g, s)
        before = m.digest(g)
        for z in (-1, 0, 1):
            m.cells(0, 1, z)
            self.assertEqual(m.digest(g), before)
        with self.assertRaises(AssertionError):
            m.support("60_16", g, dict(s, fingerprint="90"))
        with self.assertRaises(ValueError):
            m.support("3c", g, s)
        g["xy"][0, 0, 0, 0] = 1
        self.assertNotEqual(before, m.digest(g))
        for f in (
            m.b.rt.initialize,
            m.b.rt.trace_beams,
            m.b.rt.trace_reference_rays,
            m.b.rt.KerrSchild,
        ):
            with self.assertRaises(AssertionError):
                f()

    def test_offline_calibration(self):
        # Skip the suite's live class initialization and integration fixtures.
        cls = calibration.TestBeamCalibration
        names = [
            "nearest_class_brute_force",
            "class_ties",
            "trusted_crossings_and_jacobians",
            "coincident_conflict",
            "missing_classes",
            "captured_owner_features",
            "mirror_weights",
            "no_tracing_guard",
        ]
        with patch.object(cls, "setUpClass", lambda: None):
            result = unittest.TestResult()
            unittest.TestSuite(cls("test_" + name) for name in names).run(
                result
            )
            self.assertEqual(result.errors + result.failures, [])
            self.assertEqual(result.testsRun, len(names))


if __name__ == "__main__":
    unittest.main()
