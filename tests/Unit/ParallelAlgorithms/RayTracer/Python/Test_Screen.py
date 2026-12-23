# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

import spectre.RayTracer as rt


class TestScreen(unittest.TestCase):
    def test_screen(self):
        q = 2.0**22
        sites = np.array([[-1, 4, 1], [1, 4, 1], [1, 4, -1], [-1, 4, -1]]) * (
            q / 4
        )
        ids = np.arange(1, 5, dtype=np.uintp) * 10
        triangles = np.array([[30, 40, 10, 6], [10, 20, 30, 6]], np.uintp)
        rays = sites / np.linalg.norm(sites, axis=1)[:, None]
        right = np.cross(rays, [0, 0, 1])
        right /= np.linalg.norm(right, axis=1)[:, None]
        axes = np.stack([right, np.cross(rays, right)], axis=1)
        nodes = np.column_stack(
            [
                np.ones((4, 2)),
                rays,
                axes.transpose(0, 2, 1).reshape(4, 6),
                axes.reshape(4, 6),
            ]
        )
        args = ("flat", False, 8, 8, 0.5, ids, sites, triangles)
        model = rt.BeamReconstruction(*args, nodes, dyadic=True)
        diagnostics = model.diagnostics()
        self.assertEqual(diagnostics.shape, (2, 12))
        npt.assert_equal(diagnostics[:, :4], [[1, 1, 0, 0], [1, 1, 0, 0]])
        diagnostics[:] = np.nan
        npt.assert_equal(model.diagnostics()[:, 10:], 1)
        with self.assertRaises(ValueError):
            rt.BeamReconstruction(*args, nodes[:, :16].copy(), dyadic=True)
        self.assertTrue(model.diagnostics()[:, 1].all())
        p = np.array([[4.0, 4.0], [4.5, 3.5], [4.5, 3.5]])
        keys = np.array([12, 14, 14], np.uint64)
        a = model.query(p, keys, derivatives=True)
        npt.assert_equal(a["owner"], [1, 1, 1])
        npt.assert_equal(a["count"], [2, 1, 1])
        npt.assert_equal(a["decision"], 1)
        h = model.query(p, keys, derivatives=True, hermite=True)
        npt.assert_equal(h["decision"], a["decision"])
        self.assertTrue(np.isfinite(h["jet"]).all())
        npt.assert_allclose(a["direction"][0], [0, 1, 0], atol=1e-13)
        for axis in range(2):
            step = np.eye(2)[axis] * 1.0e-5
            pair = np.stack([p[1] + step, p[1] - step])
            plus, minus = model.query(pair, keys[:2], hermite=True)["direction"]
            npt.assert_allclose(
                h["jet"][1, 6:12].reshape(3, 2)[:, axis],
                (plus - minus) / 2.0e-5,
                rtol=1.0e-8,
                atol=1.0e-10,
            )
        grid = rt.C8(8, 8, False, 0.5)
        identity = rt.DirectionId(grid, "flat", "frame", "", True)
        block = rt.reconstruct_c8(model, identity, 3, 1)
        encoded = block.pack()
        self.assertEqual(
            rt.DirectionBlock.unpack(identity, 3, encoded).pack(), encoded
        )
        with self.assertRaises(ValueError):
            rt.reconstruct_c8(model, identity, 8, 1)
        with self.assertRaises(ValueError):
            rt.reconstruct_c8(
                model, rt.DirectionId(grid, "stale", "frame", "", True), 0, 1
            )
        nodes[1, 1] = 0
        partial = rt.BeamReconstruction(*args, nodes, dyadic=True)
        b = partial.query(p, keys)
        npt.assert_equal(b["decision"], [-3, -2, -2])
        npt.assert_equal(b["fallback_rows"], [0, 1])
        npt.assert_equal(b["scatter"], [0, 1, 1])
        self.assertNotIn("jet", b)
        npt.assert_equal(model.query(p, keys)["direction"], a["direction"])
        with self.assertRaisesRegex(ValueError, "decisions for key 0"):
            partial.query(p, np.zeros(3, np.uint64))
        with self.assertRaises(TypeError):
            model.query(p.astype("f"), keys)
        with self.assertRaises(ValueError):
            model.query(p[:, :1].copy(), keys)
        self.assertEqual(len(model.query(p[:0], keys[:0])["owner"]), 0)
        del model
        self.assertTrue(np.isfinite(a["jet"]).all())


if __name__ == "__main__":
    unittest.main()
