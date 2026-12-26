# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np

import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev
from spectre.RayTracer import SphericalFilter as sf


class TestSphericalFilter(unittest.TestCase):
    def test_frame(self):
        legs = np.eye(4)[[0, 1, 3, 2]]
        legs[3] *= -1
        observer = rt.ObserverState(0.0, [0.0, 0.0, 0.0], *legs)
        camera = rt.Camera.from_observer(
            observer, rt.SphericalProjection([360.0, 180.0]), [4, 2], True, 3.0
        )
        session = rt.TraceSession(rt.Minkowski(), camera, 1.0)
        policy = rt.EventPolicy()
        policy.method = rt.EventMethod.Tangent
        self.assertTrue(policy.restart_center)
        default = ev.plan(session, policy, [])
        self.assertNotIn("RestartCenter", default.key)
        policy.restart_center = False
        request = ev.plan(session, policy, [(k, k, 0.0, 0.0) for k in range(8)])
        self.assertIn("RestartCenter=0", request.key)
        table = ev.execute(session, policy, request)
        self.assertEqual(table.work()[1]["Attempts"], 8)
        with self.assertRaises(ValueError):
            sf.reconstruct(table, (sf.VERSION, default.key))
        with self.assertRaises(ValueError):
            sf.reconstruct(table, ("different seed", request.key))
        grid, nodes = sf.reconstruct(table, (sf.VERSION, request.key))
        self.assertEqual(nodes.shape, (64, 7))
        np.testing.assert_allclose(
            nodes[:, :3], [grid.direction(p) for p in grid.positions()]
        )
        self.assertTrue(np.isfinite(nodes).all())
        np.testing.assert_equal(
            sf.render(grid, nodes, 0, 8)["strict"][:, 0], np.ones(8)
        )

    def test_layout(self):
        meta = dict(
            ResolutionRight=8,
            ResolutionDown=4,
            NumRays=32,
            Projection="Spherical(AngularExtent)",
            ProjectionParameter0=360,
            ProjectionParameter1=180,
            CenterRays=1,
            OnlyUpperHalf=0,
            EventMethod="Tangent",
        )
        for field in meta:
            with self.assertRaises(ValueError):
                sf.layout({**meta, field: 3})
        grid = sf.layout(meta)
        with self.assertRaises(ValueError):
            grid.predict(np.zeros((32, 18)))
        with self.assertRaises(ValueError):
            grid.average(0, 1, np.zeros((255, 1)))
        nodes = np.full((256, 7), np.nan)
        dark = sf.render(grid, nodes, 0, 1)
        np.testing.assert_equal(dark["partition"], [[0.0, 0.0, 1.0]])
        nodes[:8, 3:] = [1.0, -1.0e-12, 0.0, 0.0]
        part = sf.render(grid, nodes, 0, 1)
        pairs = grid.occurrences(0)
        ratio = sum(w for k, w in pairs if k < 8) / sum(w for k, w in pairs)
        self.assertTrue(0 < ratio < 1)
        np.testing.assert_allclose(part["partition"], [[ratio, 0.0, 1 - ratio]])
        self.assertTrue(np.isnan(part["strict"]).all())
        self.assertEqual(part["preview_zero"][0, 4], 0.0)
        self.assertAlmostEqual(part["lower"][0, 0], grid.area(0) * ratio)
        self.assertAlmostEqual(part["upper"][0, 0], grid.area(0))
        nodes[:, 3:] = nodes[0, 3:]
        full = sf.render(grid, nodes, 0, 32)
        np.testing.assert_equal(full["strict"][:, 0], np.ones(32))
        # True checker white would violate this conditional bound.
        self.assertLess(full["upper"][0, 4], grid.area(0))


if __name__ == "__main__":
    rt.initialize(num_threads=1)
    unittest.main()
