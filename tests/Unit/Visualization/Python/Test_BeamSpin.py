# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDirections as e
from spectre.Visualization import BeamSpin as d
from spectre.Visualization import RenderBeams as rb


class TestTransferStudy(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(d.c.d.offline())

    def test_separation(self):
        p = d.camera(60).geometry()[0]
        close(p, [np.hypot(50, 0.9) * np.sin(np.pi / 3), 0, 25])
        self.assertGreater(abs(p[0] - d.b.camera(60).geometry()[0][0]), 1e-3)
        keys = np.array([[1.0, 0.0, 0.5]])
        self.assertNotEqual(
            d.v.launch_digest(keys, "spin9"), d.v.launch_digest(keys, "spin5")
        )
        plan = SimpleNamespace(
            batch=1,
            factor=3,
            filter_radius=2,
            eligible_parents=[1],
            num_requests=8,
            num_reused=1,
            requests=np.arange(32).reshape(8, 4),
            pixel_offsets=np.ones((8, 2)),
        )
        eq(d.b.check_round(plan), 1)
        plan.batch = 2
        with self.assertRaises(AssertionError):
            d.b.check_round(plan)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ref.h5"
            with self.assertRaises(ValueError):
                d.b.reserve(path, 3, 2, "key")
            d.b.reserve(path, 2, 2, "key")
            with self.assertRaises(ValueError):
                d.x.pending(path, True)
            with self.assertRaises(FileExistsError):
                d.b.reserve(path, 2, 2, "key")
            path.touch()
            self.assertFalse(d.x.pending(path, True))
        for fn in [
            d.rt.initialize,
            d.rt.KerrSchild,
            d.rt.trace_beams,
            d.rt.trace_reference_rays,
        ]:
            with self.assertRaises(AssertionError):
                fn()
        eq(d.sample(8, 2, 42), d.sample(8, 2, 42))
        self.assertFalse(
            np.array_equal(d.l.sample(8, 2, 42), d.sample(8, 2, 42))
        )
        pool = np.array([[1, 0], [2, 0], [3, 0]])
        args = (
            pool,
            np.array([[0.0, 0.0], [0.6, 0.0]]),
            np.ones(2),
            np.ones(2),
        )
        eq(d.b.greedy(*args, limit=1)[0], d.b.greedy(*args, limit=2)[0][:1])

    def test_mesh(self):
        pts = np.array([[0, 0], [0, 6], [6, 0], [6, 6]])
        labels = [0, 1, 1, 0]
        m = d.w.Mesh(pts, labels)
        with patch.object(d.w, "topology", d.opposite):
            alt = d.w.Mesh(pts, labels)
            eq(d.w.Mesh([[0, 0], [0, 1], [0, 2]], [1, 1, 1]).tri.shape, (0, 3))
        z = np.array([[0.5, 0.5], [0.25, 0.25], [1.2, 0.0]])
        base = np.array([0, 1, 1])
        eq(m.classify(z, base)[0], [0, 0, 1])
        eq(alt.classify(z, base)[0], [1, 0, 1])
        for obj in [alt, m]:
            eq(obj.classify(z, base)[0], d.w.brute(obj, z, base))
            eq(obj.classify(z, base)[1][-1], 1)
            for i in [0, 1]:
                eq(
                    obj.classify(z[:1], base[:1], np.array([i]))[0],
                    int(obj is alt),
                )
        ring = np.array(
            [
                [-5, 0],
                [-3, -4],
                [-3, 4],
                [0, -5],
                [0, 5],
                [3, -4],
                [3, 4],
                [5, 0],
            ]
        )
        for fn in [d.CANON, d.opposite]:
            eq(len(fn(ring)), 6)
            eq(fn(ring), fn(ring.copy()))
        tri = d.w.Mesh(pts[:3], [0, 1, 1])
        cuts = list(tri.bound.values())
        close(abs(d.w.cross(*cuts)), 0.25)
        flags = np.stack([m.classify(z, base)[0], alt.classify(z, base)[0]], 1)
        keep = d.x.needed(flags)
        diff = abs(flags[:, 0] - base) - abs(flags[:, 1] - base)
        eq(diff.sum(), diff[keep].sum())

    def test_sample(self):
        eq(d.select(10, 3), d.select(10, 3))
        eq(len(np.unique(d.select(524289))), 524288)
        # Enumerate every sample, including a key repeated across grids.
        samples = []
        covs = []
        for ids in itertools.combinations(range(5), 3):
            ids = np.array(ids)
            values, mat = d.expand(
                np.r_[ids, 2 * ids, 5],
                np.r_[np.arange(3), np.arange(3), -1],
                np.array([0, 0, 0, 9, 9, 9, 2]),
                5,
                3,
            )
            samples.append(values)
            covs.append(mat)
        close(np.mean(samples, 0)[[0, 9, 2]], [10, 20, 5])
        close(
            np.mean(covs, 0), np.cov(samples, rowvar=False, ddof=0), atol=1e-12
        )

    def test_directions(self):
        args = (
            np.array([[1, 2]]),
            np.array([[1.0, 2.0]]),
            np.array([[4, 5]]),
            np.array([[2, 1]]),
            3,
        )
        eq(e.nearest(*args), [1])
        eq(e.nearest(*args, np.array([[4.0, 0.2]])), [2])
        eq(e.nearest(*args, np.array([[4.0, np.inf]])), [1])
        field = e.Field.__new__(e.Field)
        field.m = d.w.Mesh([[0, 0], [0, 6], [6, 0], [6, 6]], [1, 0, 1, 1])
        field.grid = np.arange(4)
        field.z = field.m.xy
        field.lab = field.m.label
        field.xy = np.zeros((4, 2))
        field.off = field.z
        field.p = np.zeros(4, int)
        field.sid = np.arange(4)
        field.L = np.zeros(4)
        rows = dict(SkyDirection=np.tile([0.0, 0.0, 1.0], (4, 1)))
        maps = np.zeros((4, 2, 2))
        maps[:, 0, 0] = 1.0
        field.index = SimpleNamespace(
            classes=np.array(
                [rb._ESCAPED, rb._CAPTURED, rb._ESCAPED, rb._ESCAPED]
            ),
            rows=rows,
            footprints=dict(
                SkyMap=maps, Basis=np.tile(np.eye(3)[:2], (4, 1, 1))
            ),
        )
        pts = np.array([[0.4, 0.6], [0.0, 0.0]])
        for ids in ([0, 2, 3], [0, 2], [2], []):
            field.usable = np.isin(np.arange(4), ids)
            field.trees = [
                (pool, d.c.cKDTree(field.z[pool]))
                for pool in [np.arange(4), np.array(ids, int)]
            ]
            if not ids:
                with self.assertRaises(ValueError):
                    field.evaluate(0, pts)
                continue
            result = field.evaluate(0, pts)
            eq(result["lab"][0], [0, 1])
            eq(result["eligible"][0], len(ids) - 1)
            eq(result["direction"][1], np.tile([0, 0, 1], (4, 1)))
            if ids == [2]:
                eq(result["outside"][0], True)
                eq(result["owner"][0, 1:], 2)
                close(
                    result["direction"][0, 1], [np.sin(-0.6), 0, np.cos(-0.6)]
                )
        with self.assertRaises(AssertionError):
            e.hybrid(np.array([-1]), np.array([1]))
        eq(e.angle(np.eye(3)[0], np.eye(3)[1]), np.pi / 2)
        light = e.light(np.array([True, True, False]), np.eye(3))
        eq(light[:2, 0], 1.0)
        eq(light[2], 0.0)
        eq(light[:2, 1], (1 + np.eye(3)[:2]) / 2)
        # An R1 false sky adds white light against a true capture.
        eq((light[0, 0] - light[2, 0]).sum(), 3)
        u = np.tile([-1.0, 1.0], 4).reshape(1, 8, 1)
        close(e.paired_cross(u, u), [-1 / 7])
        close(e.pseudo(u, u).mean(1), [-1 / 7])
        close(e.pseudo(u, u), np.full((1, 8), -1 / 7))


if __name__ == "__main__":
    unittest.main()
