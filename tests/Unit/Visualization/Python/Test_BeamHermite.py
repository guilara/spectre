# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamHermite as h


class TestHermite(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(h.z.c.d.offline())
        self.x = np.array([[-0.5, -0.4], [0.5, -0.4], [0, 0.6]])

    def test_quadratic(self):
        def data(p):
            x, y = p.T
            return np.c_[x * x, x * y, 1 + y * y], np.stack(
                [np.c_[2 * x, y, x * 0], np.c_[x * 0, x, 2 * y]], 2
            )

        for size in [1.0, 0.03, 2.0]:
            x = self.x * size + [3, 7]
            n, t = data(x)
            p = x.mean(0, keepdims=True)
            for order in h.permutations(range(3)):
                i = list(order)
                for r in (2, 3):
                    f, j = h.raw(
                        r,
                        h.controls(x[i], n[i], t[i])[r - 1],
                        *h.basis(x[i], p),
                    )
                    for a, b in zip((f, j), data(p)):
                        close(a, b, atol=2e-11)

    def test_limits(self):
        x = self.x * 0.25
        n, t = h.analytic("double", x)
        m = h.single(x, n, t)
        a, j, _ = h.evaluate(m, 3, 0, x)
        close(a, n, atol=1e-13)
        close(j, t, atol=1e-13)
        y = x.copy()
        y[2] = [0.02, -0.3]
        other = h.single(y, *h.analytic("double", y))
        p = x[:2].mean(0)
        for r in (1, 2, 3):
            a, j, d = h.evaluate(m, r, 0, p)
            b, k, _ = h.evaluate(other, r, 0, p)
            close(a, b, atol=1e-13)
            close(j[:, 0], k[:, 0], atol=1e-12)
            self.assertGreater(h.norm(j[:, 1] - k[:, 1]), 1e-7)
        tri = h.z.w.Mesh(
            np.array([[0, 0], [1, 0], [0, 1], [1, 1]]), np.ones(4), 1
        )
        eq(
            tri.find(np.array([[0.5, 0.5], [0.5, 0.5]]))[0],
            tri.find(np.array([[0.5, 0.5]]))[0],
        )
        eq(h.z.jump_kind([True, True], [1, 1], 1.0), "jump")

    def test_gates(self):
        x = self.x
        n, t = h.analytic("flat", x)

        def gate():
            return h.eligible(n, h.controls(x, n, t), True)[0]

        self.assertTrue(gate())
        t *= 0
        self.assertTrue(gate())
        t[0, 2, 0] = -100
        self.assertFalse(gate())
        n[0] = -n[1]
        self.assertFalse(gate())
        with self.assertRaises(ValueError):
            h.build(dict(ref=1))
        with self.assertRaises(AssertionError):
            h.z.rt.KerrSchild()
        with self.assertRaises(AssertionError):
            h.z.rt.trace_beams()
        a = dict(
            xy=x,
            tri=np.array([[0, 1, 2]]),
            label=np.array([0, 1, 1]),
            usable=np.ones(3, bool),
            ids=np.arange(3),
            offset=x,
            n=n,
            t=t,
        )
        with patch.object(h.z, "table", side_effect=AssertionError):
            eq(h.build(a)[0]["why"], ["mixed"])
            a["label"][0] = 1
            a["usable"][1] = False
            eq(h.build(a)[0]["why"], ["invalid"])

    def test_isolation(self):
        for eps in [0.1, 1.0e-6, 0.0]:
            a = np.array([0.25 - eps**2, -1.0, 1.0], dtype=h.LD)
            b = np.array([a[0], a[0] - 0.5, a[0]])
            box = h.isolate(a, b, 1.0)
            eq(len(box), 2 if eps else 1)
            close(
                [(l + r) / 2 for l, r, *_ in box],
                sorted({0.5 - eps, 0.5 + eps}),
                atol=1e-9,
            )
        eq(h.isolate(a * 0, b * 0, 1)[0][2], "flat")
        for name, expected in [("fold", True), ("cusp", False)]:
            x = self.x
            u, v = h.analytic(name, x)

            def det(p):
                n, j = h.analytic(name, p[None])
                return h.dot(n, np.cross(j[:, :, 0], j[:, :, 1]))[0]

            J = h.analytic(name, np.zeros((1, 2)))[1][0]
            s, small, der = h.null_test(
                J, lambda v: (det(v * 1e-6) - det(-v * 1e-6)) / 2e-6
            )
            eq(small, 0)
            eq(der > 1e-6, expected)
        x = self.x * 0.25
        m = h.single(x, *h.analytic("double", x))
        a, b, s = h.coefficients(
            m, 3, np.array([0]), np.array([[-0.06, 0]]), np.array([[0.06, 0]])
        )
        eq([q[2] for q in h.isolate(a[0], b[0], s[0])], ["simple", "simple"])

    def test_cache(self):
        with (
            TemporaryDirectory() as folder,
            patch.object(h, "ROOT", Path(folder)),
        ):
            (h.ROOT / "lock").write_text("protocol")

            def write(tmp):
                (tmp / "map").write_text("a")

            h.stage("fixture", write)
            h.stage("fixture", lambda p: self.fail("work"), True)
            (h.ROOT / "fixture/map").write_text("b")
            with self.assertRaises(AssertionError):
                h.stage("fixture", write, True)
            with self.assertRaises(AssertionError):
                h.stage("fixture", write)

    def test_winding_and_scaling(self):
        n, t = h.analytic("wind", self.x)
        close(n[0], n[1], atol=1e-14)
        close(t[0], t[1], atol=1e-14)
        self.assertFalse(h.eligible(n, h.controls(self.x, n, t), True)[0])
        n, t = h.analytic("fold", self.x)
        p = self.x.mean(0)
        for r in (1, 2, 3):
            a, j, _ = h.evaluate(h.single(self.x, n, t), r, 0, p)
            b, k, _ = h.evaluate(
                h.single(3 * self.x + 4, n, t / 3), r, 0, 3 * p + 4
            )
            close(a, b, atol=1e-12)
            close(j, k * 3, atol=1e-12)
        # Tangency on x=0 of x+3y^2 at the cusp.
        y = np.array([-0.01, 0, 0.01])
        n, t = h.analytic("cusp", np.c_[y * 0, y])
        eq(np.sign(h.dot(n, np.cross(t[..., 0], t[..., 1]))), [1, 0, 1])
        bad = self.x.copy()
        bad[2] = bad[0]
        with self.assertRaises(np.linalg.LinAlgError):
            h.basis(bad, p)
        for x in [0.0, 1.0]:
            a = np.array([-x, 1.0])
            self.assertEqual(
                h.isolate(a, np.array([-x, 1 - x]), 1.0)[0][2], "endpoint"
            )


if __name__ == "__main__":
    unittest.main()
