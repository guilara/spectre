# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamBoundary as w


class TestBoundary(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(w.c.d.offline())

    def test_mesh(self):
        pts = np.array([[0, 0], [6, 0], [0, 6], [6, 6]])
        y = np.array([0, 1, 0, 1])
        mesh = w.Mesh(pts, y)
        for p in itertools.permutations(range(4)):
            m = w.Mesh(pts[list(p)], y[list(p)])
            eq(m.digest, mesh.digest)
        eq(w.Mesh(np.vstack((pts, pts[0])), np.r_[y, 0]).digest, mesh.digest)
        invalid = w.Mesh(np.vstack((pts, pts[0])), np.r_[y, 1])
        self.assertTrue((~invalid.valid).all())
        eq(len(w.Mesh([[0, 0], [1, 0], [2, 0]], [0, 1, 0]).tri), 0)
        z = np.array(
            [[0.0, 0.0], [0.5, 0.5], [0.51, 0.51], [1.0, 1.0], [1.1, 0.0]]
        )
        base = np.zeros(5, int)
        eq(mesh.classify(z, base), ([0, 0, 1, 1, 0], [0, 0, 0, 0, 1]))
        eq(mesh.find(z)[1], 0)
        mesh.adjust({}, [])
        eq(mesh.classify(z, base)[0], [0, 0, 1, 1, 0])
        mesh.adjust({(0, 3): [[0.0, 0.0], [0.5, 0.5]]}, [])
        eq(
            mesh.classify(
                np.array([[0.25, 0.25], [0.3, 0.3]]), np.zeros(2, int)
            )[0],
            [0, 1],
        )
        mesh.adjust({}, [(0, 3)])
        eq(mesh.classify(z, base)[1], [2, 2, 2, 2, 1])
        eq(w.Mesh(pts, [1] * 4).classify(z, base)[0], [1, 1, 1, 1, 0])
        close(w.distance(z, w.segments(m, 0))[:3], [0.5, 0, 0.01])
        close(w.distance(z, w.segments(m, 1))[:3], [0.5, 0, 0.01])
        # The nearest owner stays captured but the triangle predicts sky.
        tri = w.Mesh([[0, 0], [12, 0], [0, 6]], [0, 1, 1])
        xy = np.array([[0.8, 0.3]])
        eq(np.argmin(np.linalg.norm(xy - tri.xy, axis=1)), 0)
        eq(tri.classify(xy, np.array([0]))[0], 1)

    def test_bracket(self):
        e = {
            (0, 2): dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)]),
            (0, 1): dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)]),
        }
        eq(w.pick(e), (0, 1))
        it = e[(0, 1)]
        for i in range(5):
            mid = tuple(np.mean(it["ends"], axis=0))
            w.update(it, mid, int(mid[0] > 0.37))
            close(np.ptp(it["ends"], axis=0)[0], 2.0 ** (-i - 1))
            self.assertLessEqual(
                abs(np.mean(it["ends"], axis=0)[0] - 0.37), 2.0 ** (-i - 2)
            )
        eq(w.pick(e), (0, 2))
        w.update(e[(0, 2)], (0.5, 0.0), -1)
        eq(w.pick(e), (0, 1))
        # True boundary .51, captured midpoint moves nearest cut to .75.
        self.assertGreater(abs(0.75 - 0.51), abs(0.5 - 0.51))
        eq(w.encode((-3.0, 0.0)), (0, -0.5, 0.0))
        eq(w.encode((3.0, 0.0)), (1, -0.5, 0.0))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "step.json"
            eq(w.journal(path, dict(key=1)), w.journal(path, dict(key=1)))
            with self.assertRaises(AssertionError):
                w.journal(path, dict(key=2))

    def test_sampling(self):
        eq(w.choose(20, 6), w.choose(20, 6))
        pop = np.arange(40.0).reshape(5, 8)
        samples = [
            pop[list(ids)] for ids in itertools.combinations(range(5), 3)
        ]
        close(
            np.mean([w.covariance(s, 5) for s in samples], axis=0),
            np.cov([s.sum(0) * 5 / 3 for s in samples], rowvar=False, ddof=0),
        )
        eq(w.covariance(pop, 5), 0)
        result = w.uncertainty(pop[0], np.zeros((8, 8)))
        close(result["se"], pop[0].std(ddof=1) / np.sqrt(8))
        d = dict(
            mean=2.0,
            se=0.1,
            adjLo=1.0,
            adjHi=3.0,
            lo=1.8,
            hi=2.2,
            lower=2.0,
            upper=2.0,
        )
        eq(w.decision(d, d, 0)["status"], "improvement")
        eq(w.decision(d, dict(d, mean=1.0), 0)["status"], "inconclusive")
        for i, j, k in itertools.product((0, 1), repeat=3):
            eq(abs(i - k) - abs(j - k), (j - i) * (2 * k - 1))
        with self.assertRaises(AssertionError):
            w.b.rt.initialize()

    def test_geometry_and_localization(self):
        vertices = [[0, 0], [6, 0], [0, 6], [6, 6]]
        mesh = w.Mesh(vertices, [0, 1, 0, 1])
        nodes = w.l.sample(8, 0, 0)
        eq(nodes, w.l.sample(8, 0, 0))
        base = np.zeros(len(nodes), int)
        pred = mesh.classify(nodes, base)[0]
        eq(pred, w.brute(mesh, nodes, base))
        eq(
            pred,
            np.concatenate(
                [
                    mesh.classify(chunk, np.zeros(len(chunk), int))[0]
                    for chunk in np.array_split(nodes, 9)
                ]
            ),
        )
        p = dict(
            ids=np.array([0]),
            nodes=np.array([[0.5, 0.5], [0.3, 0.5], [-0.1, 0.1]]),
            w=np.array([0.25, 0.5, 0.25]),
        )
        weights, mass, outside, invalid = w.order_weights(mesh, p)
        close(
            [sum(weights.values()), mass.sum(), outside, invalid],
            [0.75, 0.75, 0.25, 0],
        )
        before = w.state(mesh, weights)
        after = w.state(mesh, weights)
        edge = w.pick(after)
        w.update(after[edge], (3.0, 3.0), 1)
        eq(before[edge]["depth"], 0)
        eq(after[edge]["depth"], 1)
        unknown = np.full(len(nodes), -1)
        eq(mesh.classify(nodes, unknown), (unknown, np.full(len(nodes), 3)))
        for i, j, ref in itertools.product((0, 1), repeat=3):
            labels = np.stack([np.full(len(nodes), i), pred, j + base], axis=1)
            need = w.x.needed(labels)
            loss = abs(labels - ref)
            eq(
                (loss[:, 0] - loss[:, 1]).sum(),
                (loss[need, 0] - loss[need, 1]).sum(),
            )
        shared = np.array([[0.25, 0.25], [0.26, 0.26]])
        mesh.adjust({(0, 3): [[0.0, 0.0], [0.5, 0.5]]}, [])
        for face in (0, 1):
            eq(
                mesh.classify(shared, np.zeros(2, int), np.full(2, face))[0],
                [0, 1],
            )

    def test_limits(self):
        pts = np.array([[0, 0], [6, 0], [0, 6], [6, 6]])
        xy = pts / 6

        def curved(z):
            return (z[:, 0] > 0.5 + 0.25 * z[:, 1] * (1 - z[:, 1])).astype(int)

        def island(z):
            return (np.linalg.norm(z - 0.5, axis=1) < 0.1).astype(int)

        def folds(z):
            return np.logical_xor(
                z[:, 0] > 0.7, (z[:, 0] > 0.1) & (z[:, 0] < 0.3)
            ).astype(int)

        for rule, point in [
            (curved, [0.53, 0.5]),
            (island, [0.5, 0.5]),
            (folds, [0.2, 0.0]),
        ]:
            m = w.Mesh(pts, rule(xy))
            point = np.array([point])
            self.assertNotEqual(
                m.classify(point, np.zeros(1, int))[0][0], rule(point)[0]
            )
        item = dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)])
        w.update(item, (0.5, 0.0), folds(np.array([[0.5, 0.0]]))[0])
        eq(item["ends"][0], (0.5, 0.0))
        self.assertLess(0.3, item["ends"][0][0])
        eq(w.pick({}), None)

    def test_reuse_and_interruption(self):
        eq(len(w.choose(524289)), 524288)
        keys = np.array([[1.0, 0.25, 0.0], [1.0, 0.25, 0.0], [2.0, -0.25, 0.0]])
        unique, occ = w.l.dedup(keys)
        eq(len(unique), 2)
        eq(unique[occ], keys)
        with self.assertRaises(ValueError):
            w.c.enforce([dict(id=0, count=3)], 2)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.h5"
            self.assertTrue(w.x.pending(path, False))
            w.b.reserve(path, 1, 1, "test")
            with self.assertRaises(ValueError):
                w.x.pending(path, True)
            path.touch()
            self.assertFalse(w.x.pending(path, True))
            with self.assertRaises(ValueError):
                w.x.pending(path, False)
            log = Path(tmp) / "selection.json"
            w.journal(log, dict(state="before", edge=[0, 1]))
            with self.assertRaises(AssertionError):
                w.journal(log, dict(state="after", edge=[0, 1]))
        eq(
            w.l.signed(np.array([0]), np.array([1]), np.array([-1]))["low"],
            [-1],
        )

    def test_causal_replay(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        grid = np.array([[0, 0], [6, 0], [0, 6], [3, 0]])
        search = SimpleNamespace(
            keys=np.array([[0, 0], [1, 0], [128, 0], [1, 1]]),
            off=np.array([[0, 0], [0, 0], [0, 0], [-0.5, 0]]),
            label=np.array([0, 1, 0, 1]),
        )
        mesh = w.Mesh(grid[:3], search.label[:3])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.stack.enter_context(patch.object(w, "ROOT", root))
            self.stack.enter_context(
                patch.object(
                    w, "ORDERS", {"first": ("B", 1), "second": ("B", 1)}
                )
            )
            self.stack.enter_context(
                patch.object(w, "check_initial", return_value="locked")
            )
            self.stack.enter_context(
                patch.object(
                    w,
                    "foundation",
                    return_value=({}, search, grid, {"B": np.arange(3)}),
                )
            )
            self.stack.enter_context(
                patch.object(w.x, "read", return_value=({"old": []}, {}))
            )
            self.stack.enter_context(
                patch.object(w.x, "archived", return_value=None)
            )
            w.b.seal(
                root / "initial60_B.json",
                dict(topology=mesh.digest, weights=[[0, 2, 1.0]]),
            )
            w.orders(60)
            w.orders(60, True, True)
            result = w.b.read(root / "orders60.json")
            eq(result["new"], 0)
            for item in result["orders"].values():
                eq(item["count"], 1)
                eq(item["history"][0]["source"], "archive")
            search.label[3] = 0
            with self.assertRaises(AssertionError):
                w.orders(60, True, True)


if __name__ == "__main__":
    unittest.main()
