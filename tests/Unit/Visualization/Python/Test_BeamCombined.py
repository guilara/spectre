# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from numpy.testing import assert_equal as eq
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamCombined as x


class TestCombined(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(x.c.d.offline())

    def test_selection(self):
        cut = 1 / 3
        eq(
            x.flag(
                np.array([0, 0, 0, -1, 1, 0]),
                np.array([cut, np.nextafter(cut, 0), np.nan, 0.1, 0.1, 0.1]),
                [False] * 5 + [True],
            ),
            [False, True, False, False, False, False],
        )
        self.assertFalse(x.l.outranks(1.0, 1.0, 2, 1))
        self.assertTrue(x.l.outranks(1.0, 1.0, 1, 2))
        eq(x.c.d.visible(np.array([x.v.FLAGGED_CROSSING])), -1)

    def test_oracle(self):
        keys = x.r.canonical_keys([[0, 1], [1, 0], [0, -1], [-1, 0], [0, 0]])
        z = np.array([[0.0, 0.0], [0.0, 0.0], [1 / 6, 0.0], [0.0, 1 / 6]])
        w = np.ones(4)
        base = np.ones(4)
        for prefix in ([], [[0, 0]], [[0, 0], [1, 0]]):
            order, gains, _ = x.placement(keys, z, w, base, prefix, 8)
            dist = base.copy()
            for pt in prefix:
                dist = np.minimum(
                    dist, x.r.squared_distances(z, np.array(pt) / 6)
                )
            for key, gain in zip(order, gains):
                values = x.r.dense_gains(keys, z, w, dist)
                eq(keys[np.argmax(values)], key)
                eq(values.max(), gain)
                dist = np.minimum(
                    dist, x.r.squared_distances(z, np.array(key) / 6)
                )
            eq(dist, 0)
            self.assertLess(len(order), 8)
            self.assertFalse(any(k in prefix for k in order))
            for saved_labels in ([0, 1], [1, 0]):
                eq(x.placement(keys, z, w, base, prefix, 8)[0], order)
        eq(x.placement(keys, z, w, base, [], 1)[0], [[0, 0]])
        eq(len(x.r.canonical_keys([[0, 0], [0, 0]])), 1)

    def test_sparse(self):
        base, e, mid, y, r = np.array(
            list(itertools.product((0, 1), repeat=5))
        ).T
        hit = x.needed(np.column_stack([base, e, mid, y]))
        self.assertTrue(np.any(hit & (e == base) & (y != base)))
        truth = np.where(hit, r, -1)

        def gain(a, b):
            g = x.transitions(a, b, truth, base)
            eq(g["gain"], abs(a - r) - abs(b - r))
            return g["gain"]

        eq(gain(e, y), gain(mid, y) - gain(mid, e))
        eq(x.l.BOUNDS[0, 1, -1], [-1, 1])
        eq(x.l.BOUNDS[0, 0, -1], [0, 0])
        eq(x.needed(np.array([[0, -1], [1, 1]])), [True, False])
        eq(
            x.b.h.variance(
                [(4, np.array([[1.0, 1.0], [0.0, 0.0]])), (1, np.ones((1, 2)))],
                5,
            )[0],
            0.6,
        )

    def test_end_to_end(self):
        # Two saved donors, one withheld E position and one shared C point.
        points = np.array(
            [[0.05, 0.0], [0.12, 0.0], [0.4, 0.0], [0.551, 0.0], [0.9, 0.0]]
        )
        base = np.array([[0, 0], [6, 0]])
        pool = x.r.canonical_keys([[1, 0], [2, 0], [3, 0], [4, 0]])

        def predict(keys, labels):
            distances = (
                (points[:, None, :] - np.array(keys)[None, :, :] / 6) ** 2
            ).sum(2)
            return np.array(labels)[distances.argmin(1)], distances.min(1)

        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [1, 0], axis=1))
        eq(mask, False)
        # A trusted escape just outside the captured region.
        base[1, 0] = 3
        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [0.5, 0], axis=1))
        eq(mask, False)
        points[1, 0] = 0.2
        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [0.5, 0], axis=1))
        eq(np.flatnonzero(mask), [1])
        pool = pool[pool[:, 0] != 3]

        def choose(prefix):
            return x.placement(pool, points, mask.astype(float), d, prefix, 1)[
                0
            ]

        order = choose([])
        eq(order, [[1, 0]])
        eq(choose([[1, 0]]), [])
        # Availability of an omitted E row changes cost only.
        union = x.r.canonical_keys(order + [[1, 0]])
        eq(len(union), 1)
        for outcome in (0, 1):
            eq(choose([]), order)
            y, _ = predict(base.tolist() + order, [0, 1, outcome])
            truth = (points[:, 0] > 0.15).astype(int)
            selected = x.needed(np.column_stack([baseline, y]))
            result = x.transitions(
                baseline, y, np.where(selected, truth, -1), baseline
            )
            eq(result["gain"], abs(baseline - truth) - abs(y - truth))
        with self.assertRaises(ValueError):
            x.check_cost(dict(arms={"E52+C14": {"K": 65}}))
        with self.assertRaises(ValueError):
            x.check_cost(
                dict(arms={"E52+C14": {"K": 66}}, ids=list(range(180)))
            )

    def test_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "new.h5"
            launch = x.c.phase.launches([1], x.l.sample(8, 0, 1)[:5])
            m = dict(
                digest="seal", fingerprint=x.v._sha256("ray"), rayKey="ray"
            )
            ch = x.chunks(launch, m["fingerprint"])[0]
            with self.assertRaises(ValueError):
                x.chunks(launch, m["fingerprint"], 4)
            eq(x.l.run(path, m, ch, launch, FakeReferenceTracer), 5)
            eq(x.l.run(path, m, ch, launch, self.fail), 0)
            with self.assertRaises(AssertionError):
                x.l.run(path, dict(m, rayKey="other"), ch, launch, self.fail)
            self.assertFalse(x.pending(path, True))
            with self.assertRaises(ValueError):
                x.pending(path, False)
            path.unlink()
            with self.assertRaises(ValueError):
                x.pending(path, True)


if __name__ == "__main__":
    unittest.main()
