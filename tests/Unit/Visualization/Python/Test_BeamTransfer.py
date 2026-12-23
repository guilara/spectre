# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose, assert_equal

from spectre.Visualization import BeamTransfer as b


class TestTransfer(unittest.TestCase):
    def test_block_covariance(self):
        # Perfectly anticorrelated neighbors cancel within each draw.
        design = dict(
            parents=[0, 1, 2],
            strata=[dict(Nh=4, nh=2, chosen=[0, 1], code=[0, 0])],
        )
        x = np.tile([0.0, 2.0], 4)
        result, records, units = b.estimate(
            design, np.stack([x, 2 - x, x * 0]), 8, details=True
        )
        self.assertEqual(result["mean"], 0.5)
        self.assertEqual(result["variance"], 0.125)
        self.assertEqual(result["conditional"], 0.0)
        self.assertEqual(records[0]["nonzero"], 1)
        self.assertEqual([u["pi"] for u in units], [0.5, 0.5])

    def test_camera(self):
        with b.c.d.offline():
            pos, direction, up, right = b.camera(60).geometry()
            assert_allclose(
                pos, [np.sqrt(2500.25) * np.sqrt(3) / 2, 0, 25], atol=1.0e-13
            )
            assert_allclose(np.cross(direction, up), right)
            self.assertGreater(up[2], 0)
            self.assertLess(abs(b.camera(90).geometry()[0][2]), 1.0e-13)

    def test_cost(self):
        grid = b.r.subdivision_grid(3)
        off = grid[np.any(grid != 0, axis=1)]
        plan = SimpleNamespace(
            batch=1,
            factor=3,
            filter_radius=2,
            num_reused=1,
            num_requests=8,
            eligible_parents=[2],
            pixel_offsets=off,
            requests=np.c_[np.full(8, 2), np.arange(1, 9), off],
        )
        self.assertEqual(b.check_round(plan), 1)
        plan.num_reused = 0
        with self.assertRaises(AssertionError):
            b.check_round(plan)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "a.h5"
            with self.assertRaises(ValueError):
                b.reserve(path, 9, 8, "60")
            b.reserve(path, 8, 8, "60")
            with self.assertRaises(FileExistsError):
                b.reserve(path, 8, 8, "60")
            with self.assertRaises(AssertionError):
                b.receipt(path, 8, "90")

    def test_placement(self):
        rng = np.random.default_rng(102)
        z = rng.normal(size=(81, 2))
        a = rng.random(81)
        d = rng.random(81)
        keys = b.r.disk_offsets()
        for weight in (a, np.full(81, 1 / 512), np.zeros(81)):
            result = b.r.greedy_placement(keys, z, weight, d, 66)
            chosen, gains = b.greedy(keys[::-1], z, weight, d)
            self.assertEqual(chosen, result.keys.tolist())
            self.assertEqual(gains, result.gains)
        tie = b.greedy(
            [[-1, 0], [1, 0]], np.zeros((1, 2)), np.ones(1), np.ones(1)
        )
        self.assertEqual(tie[0], [[-1, 0]])

    def test_blocks_and_points(self):
        ids = np.array([0, 1, 3, 128, 129, 12160])
        self.assertEqual(
            b.blocks(ids), {0: [0, 1], 1: [2], 64: [3, 4], 6080: [5]}
        )
        data = dict(
            parent=ids, E=ids == 0, M=ids == 1, visibility=np.ones((6, 512))
        )
        m = dict(keys=[[0, 0]])
        before = b.r._sha256_json(m)
        strata, sample = b.design(data, m)
        assert_equal(sample, ids.tolist())
        self.assertTrue(all(x["pi"] == 1 for x in strata))
        self.assertEqual(strata[0]["code"], (0, 0))
        self.assertEqual(b.r._sha256_json(m), before)
        a = b.points(0, 7, 3)
        self.assertEqual((a[:, 0] > 0).mean(), 0.5)
        assert_equal(a, b.points(0, 7, 3))
        self.assertFalse(np.array_equal(b.points(1, 7, 3), b.points(2, 7, 3)))
        self.assertFalse(np.array_equal(a, b.points(0, 7, 4)))
        with b.c.d.offline(), self.assertRaises(AssertionError):
            b.rt.trace_beams()

    def test_localization(self):
        base = dict(ray=np.zeros(3, int), sid=np.zeros(3, int), dist=np.ones(3))
        new = dict(
            ray=np.zeros(3, int),
            sid=np.array([1, 1, 0]),
            dist=np.array([0.0, 1.0, 1.0]),
        )
        # Addition at +1. Tied nodes may keep the center or switch.
        x = np.array([[1.0, 0.0], [0.0, 0.0], [-1.0, 0.0]])
        extra = np.array([[0.0, 1.0, 1.0, 0.0]])
        b.validate_changes(base, new, 0, x, extra)
        new["sid"][1] = 0
        b.validate_changes(base, new, 0, x, extra)
        new["sid"][2] = 1
        with self.assertRaises(AssertionError):
            b.validate_changes(base, new, 0, x, extra)
        a = np.array([0, 1, 1, 0, 0])
        z = np.array([1, 0, 1, 0, 1])
        ref = np.array([1, 1, 0, -1, -1])
        y = b.paired(a, z, ref)
        assert_equal(y["gain"], [1, -1, 0, 0, 0])
        assert_equal(y["gainLow"], [1, -1, 0, 0, -1])
        assert_equal(y["gainHigh"], [1, -1, 0, 0, 1])

    def test_design(self):
        s = dict(
            parents=[0, 1, 2, 5],
            strata=[
                dict(code=[0, 1], Nh=4, nh=2, chosen=[0, 1], pi=0.5),
                dict(code=[2, 0], Nh=1, nh=1, chosen=[2], pi=1.0),
            ],
        )
        data = np.repeat([[0.5], [0.5], [3.0], [2.0]], 8, axis=1)
        est = b.estimate(s, data, 7)
        self.assertAlmostEqual(est["mean"], 10 / 7)
        self.assertAlmostEqual(est["variance"], 8 / 49)
        self.assertEqual(est["df"], 1)
        self.assertEqual(b.classify(est, True), "inconclusive")
        self.assertEqual(b.classify(est, False), "unresolved")
        self.assertEqual(
            b.classify(b.estimate(s, data * 0, 7), True), "inconclusive"
        )
        s["strata"][1]["Nh"] = 3
        with self.assertRaises(ValueError):
            b.estimate(s, data, 7)

    def test_isolation(self):
        m = dict(
            keys=[[0, 1], [2, 3], [4, 5]],
            costs=[1],
            arms={
                a: dict(order=[k])
                for a, k in zip("EMU", [[4, 5], [2, 3], [0, 1]])
            },
        )
        self.assertEqual(
            b.prefixes(m), {"B": [], "E1": [2], "M1": [1], "U1": [0]}
        )
        ids = np.arange(400)
        p = dict(
            parent=ids, E=ids < 20, M=ids < 30, visibility=np.ones((400, 1))
        )
        first, sample = b.design(p, m)
        self.assertEqual(len(sample), 128)
        self.assertEqual(b.design(p, m)[1], sample)
        self.assertTrue(any(x["code"][0] == 4 for x in first))
        self.assertTrue(all(x["pi"] > 0 for x in first))

    def test_common_support(self):
        state = dict(
            code=np.array([b.v.SKY, b.v.CAPTURED_OUTCOME]),
            direction=np.array([[1.0, 0.0, 0.0], [np.nan] * 3]),
            ray=np.array([0, 0]),
            sid=np.zeros(2),
            dist=np.ones(2),
            extent=np.array([8.0, np.nan]),
        )
        labels = ["B"] + [a + str(k) for k in (26, 52, 66) for a in "EMU"]
        with b.c.d.offline():
            rows, local = b.geometry(
                [state] * 10,
                state["code"],
                state["direction"],
                labels,
                [26, 52, 66],
            )
        for k in (26, 52, 66):
            self.assertEqual(rows["B"]["joint" + str(k)], 0.5)
            self.assertEqual(local["union" + str(k)], 0)
            self.assertEqual(rows["M" + str(k) + "-E"]["gain"], 0)
        self.assertEqual(local["unionAll"], 0)


if __name__ == "__main__":
    unittest.main()
