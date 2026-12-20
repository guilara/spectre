# Distributed under the MIT License.
# See LICENSE.txt for details.

import itertools
import unittest

import numpy as np
from numpy.testing import assert_allclose as close

from spectre.Visualization import BeamHermite as h
from spectre.Visualization import BeamMacro as ct


def polynomial(pts, cubic):
    u, v = pts[..., 0], pts[..., 1]
    w = 0 * u
    n = np.stack([u**2 + v + cubic * u * v**2, u - v**2, 1 + w], -1)
    dx = np.stack([2 * u + cubic * v**2, 1 + w, w], -1)
    dy = np.stack([1 + 2 * cubic * u * v, -2 * v, w], -1)
    return n, np.stack([dx, dy], -1)


class TestBeamMacro(unittest.TestCase):
    def test_reproduction(self):
        x = np.array([[0.1, 0.2], [1.1, 0.45], [0.5, 1.6]])
        X = x[np.array(list(itertools.permutations(range(3))))]
        edges = np.stack([X, np.roll(X, -1, axis=1)], axis=2)
        for sign in [-1, 1]:
            m = ct.normals(edges) * sign
            mat, cond, err = ct.operator(X, m)
            self.assertTrue(np.all(err < 1.0e-12))
            self.assertTrue(np.all(cond < 200))
            child = ct.children(X)
            for degree in [0, 1]:
                n, t = polynomial(X, degree)
                g = ct.estimate(t, m)
                if degree:
                    g = (polynomial(edges.mean(2), degree)[1] @ m[..., None])[
                        ..., 0
                    ]
                ctrl = ct.controls(mat, n, t, g)
                for bary in [
                    [0.2, 0.3, 0.5],
                    [0, 0.5, 0.5],
                    [0.5, 0.5, 0],
                    [0, 0, 1],
                ]:
                    p = np.asarray(bary) @ child

                    def raw(u):
                        return h.raw(3, ctrl, *h.basis(child, u))

                    f, T = raw(p)
                    a, b = polynomial(p, degree)
                    close(f, a, atol=2.0e-13)
                    close(T, b, atol=2.0e-12)
                    for r in np.eye(2) * 1.0e-6:
                        fd = (
                            h.normalize(*raw(p + r))[0]
                            - h.normalize(*raw(p - r))[0]
                        ) / 2.0e-6
                        close(
                            fd, h.normalize(f, T)[1] @ (r / 1.0e-6), atol=2.0e-8
                        )
        g[0, 0] = np.nan
        with self.assertRaises(ValueError):
            ct.controls(mat, n, t, g)
        self.assertFalse(ct.valid(n, -n[:, :, None, :]).any())

    def test_shared(self):
        x = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
        tri = np.array([[0, 1, 2], [2, 3, 0]])
        edges, idx = ct.edges(tri)
        self.assertEqual(len(edges), 5)
        self.assertEqual(idx[0, 2], idx[1, 2])
        m = ct.normals(x[edges])[idx]
        mat, *_ = ct.operator(x[tri], m)
        n, t = polynomial(x[tri], 0)
        c = ct.estimate(t, m)
        close(c[:, 2], np.repeat(c[:1, 2], 2, 0))
        c[:, 2] += np.array([0.1, 0.2, 0.3])
        C = ct.controls(mat, n, t, c)
        for l in np.linspace(0, 1, 9):
            pt = np.array([l, l])
            raw = h.raw(3, C[:, 2], *h.basis(ct.children(x[tri])[:, 2], pt))
            for vec in [*raw, *h.normalize(*raw)]:
                close(vec[0], vec[1], atol=1.0e-12)
        X = x[tri]
        X[:, 2] = X[:, 0] + 1.0e-11
        with self.assertRaises(ValueError):
            ct.operator(X, m)
        with self.assertRaises(ValueError):
            ct.normals(np.zeros((2, 2)))


if __name__ == "__main__":
    unittest.main()
