# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamVariation as v


class TestVariation(unittest.TestCase):
    def test_transport(self):
        a = np.array([[1.0, 0, 0]])
        b = np.array([[0.0, 1, 0]])
        t = np.array([[[0.0, 0], [1.0, 0], [0, 2.0]]])
        w = v.transport(a, b, t)
        close(w, [[[-1, 0], [0, 0], [0, 2]]])
        eq(v.transport(a, a, t), t)
        eq(v.transport(b, a, w), t)
        self.assertTrue(np.isnan(v.transport(a, -a, t)).all())
        with self.assertRaises(AssertionError):
            v.transport(b, a, t)

        def site(n, t):
            return dict(
                n=n,
                t=t,
                label=np.array([1]),
                usable=np.array([True]),
                identity=np.zeros((1, 4)),
                angular=np.array([2.0]),
            )

        n = site(a, t)
        m = site(b, w)
        for left, right in [(n, n), (n, m), (m, n)]:
            eq(v.mix(left, right)["t"], left["t"])
        self.assertFalse(v.mix(n, m, 0.1)["usable"][0])
        eq(v.mix(n, site(a, 2 * t))["t"], 2 * t)
        eq(v.mix(site(a, 2 * t), n)["t"], t)
        singular = v.mix(n, site(a, 0 * t))
        self.assertTrue(singular["usable"][0])
        self.assertFalse(singular["reliable"][0])
        m["usable"][:] = False
        self.assertEqual(v.mix(n, m)["label"][0], -1)
        m["label"][:] = 0
        self.assertFalse(v.mix(n, m)["usable"][0])
        self.assertTrue(np.isnan(v.mix(n, m)["t"]).all())
        self.assertEqual(v.mix(m, m)["label"][0], 0)

    def test_gains(self):
        g = v.gains([3, 4, 5, 1])
        eq([g["AB"], g["CD"], g["interaction"], g["net"]], [-1, 4, -5, 2])
        eq(g["GT"] + g["Gn"], 2)
        self.assertTrue(np.isnan(v.gains([np.nan] * 4)["net"]))
        # Equal endpoint derivative, zero trapezoid defect, two folds.
        # f(x)=x+sin(2 pi x)/pi - sin(4 pi x)/(2 pi).
        x = np.linspace(0, 1, 1025)
        y = (
            x
            + np.sin(2 * np.pi * x) / np.pi
            - np.sin(4 * np.pi * x) / (2 * np.pi)
        )
        dy = 1 + 2 * np.cos(2 * np.pi * x) - 2 * np.cos(4 * np.pi * x)
        close(y[-1] - y[0], (dy[0] + dy[-1]) / 2)
        eq(np.count_nonzero(np.diff(np.signbit(dy))), 2)

    def test_event(self):
        y = np.array([1.0, 0, 0, 1, 0, 0, 0])
        f = np.array([1.0, 0, 0, 0, 1, 0, 0])
        w = np.eye(7, 2)
        wc, s = v.correct(y, f, w)
        eq(wc[0], 0)
        eq(s[1, 0], 1)
        with self.assertRaises(ValueError):
            v.correct(y, 0 * f, w)
        a = {
            k: np.zeros((1, 31))
            for k in (
                "identity",
                "LaunchAxes",
                "LaunchDirection",
                "PixelJacobian",
                "LaunchEnergy",
                "audit",
            )
        }
        v.check_launch(a, a)
        with self.assertRaises(AssertionError):
            v.check_launch(a, dict(a, LaunchAxes=a["LaunchAxes"] + 1))


if __name__ == "__main__":
    unittest.main()
