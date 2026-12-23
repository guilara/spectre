# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamHermite as h
from spectre.Visualization import BeamPair as p
from spectre.Visualization import BeamSpatial as s

X = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])


def field(d, values):
    return np.array(
        [[values[k.count(1)], k.count(2) / d, 1.0] for k in h.powers(d)]
    )


class TestSpatial(unittest.TestCase):
    def test_probe_geometry(self):
        t = np.tile(np.eye(3, 2), (3, 1, 1))
        f = s.features(X, np.c_[X, np.ones(3)], t)
        close(
            [f[k] for k in ("longest", "a", "R", "D", "s", "W")],
            [np.sqrt(2), np.sqrt(2), 0, 0, 1, 0],
        )
        t[2, :, 1] = 0
        self.assertTrue(np.isnan(s.features(X, np.c_[X, np.ones(3)], t)["W"]))
        eq(s.vertices("3"), (1 - np.eye(3)) / 2)
        eq(s.vertices("00"), [[1, 0, 0], [0.75, 0.25, 0], [0.75, 0, 0.25]])

    def test_representable_and_fold(self):
        # The polynomial before normalization has linear y, cubic x.
        pt = np.array([0.31, 0.33])
        for d, values in [
            (1, [0.0, 1.0]),
            (2, [0.0, -1.0, 1.0]),
            (3, [0.0, 3.0, -2.0, 1.0]),
        ]:
            c = field(d, values)

            def jet(p0):
                return h.normalize(*h.raw(d, c, *h.basis(X, p0)))

            n, t, j = jet(pt)
            step = np.eye(2) * 1.0e-6
            fd = np.array(
                [(jet(pt + e)[0] - jet(pt - e)[0]) / 2.0e-6 for e in step]
            )
            close(fd.T, t, atol=1.0e-9)
            close(n @ np.cross(*fd), j, atol=1.0e-8)
            if d == 3:
                corrected = s.center(X, c, pt, n)
                close(corrected, c, atol=1.0e-14)
                # Roots stay on either side of the center.
                for u, sign in [(0.0, 1), (0.5, -1), (0.9, 1)]:
                    p0 = np.array([u, 0.05])
                    b, g = h.basis(X, p0)
                    self.assertGreater(
                        sign * h.normalize(*h.raw(3, corrected, b, g))[2], 0
                    )
        c = field(3, [0.0, 1.0, 2.0, 3.0])
        old = c.copy()
        old[-1] += [0.0, 0.0, 0.5]
        at = X.mean(0)
        b, g = h.basis(X, at)
        f, _ = h.raw(3, c, b, g)
        direction = f / np.linalg.norm(f)
        corrected = s.center(X, old, at, direction)
        close(h.normalize(*h.raw(3, corrected, b, g))[0], direction)
        close(
            h.raw(3, old, b, g)[1], h.raw(3, corrected, b, g)[1], atol=1.0e-14
        )

    def test_unavailable(self):
        n = np.eye(3) + 1.0
        n /= np.linalg.norm(n, axis=1)[:, None]
        a = dict(
            xy=X,
            tri=np.array([[0, 1, 2]]),
            label=np.array([0, 1, 1]),
            n=n,
            t=np.zeros((3, 3, 2)),
            usable=np.array([False, True, True]),
            ids=np.arange(3),
            offset=X,
        )
        for lab, expected in [
            ([0, 0, 0], "capture"),
            ([0, 1, 1], "mixed"),
            ([1, 1, 1], "invalid"),
        ]:
            a["label"] = np.array(lab)
            model, _ = h.build(a)
            self.assertFalse(model["ok"][0])
            eq(model["why"][0], expected)

    def test_sign(self):
        for scale in [1.0, 1.0e-100, -1.0]:
            a = field(1, [0, scale])
            for v in [X, X[[0, 2, 1]]]:
                c, q = s.numerator(v, a, 1)
                close([i / q for i in c], np.sign(np.linalg.det(v[1:])) * scale)
        for d, vals in [
            (2, [0, -1, 1]),
            (3, [0, 3, -2, 1]),
            (3, [0, 1, 0, 1]),
        ]:
            c = field(d, vals)
            leaves, w, n = s.certify(X, c, d, 4)
            self.assertLessEqual(n, 4096)
            self.assertIn(0, dict(leaves).values())
            eq(set(w), {1} if vals == [0, 1, 0, 1] else {-1, 1})
            a, q = s.numerator(X, c, d)
            for u in [0.1, 0.3, 0.5, 0.7]:
                b, g = h.basis(X, np.array([u, 0.1]))
                f, t = h.raw(d, c, b, g)
                exact = sum(
                    v / q * s.mult(i) * np.prod(b**i)
                    for i, v in zip(s.indices(3 * d - 2), a)
                )
                close(exact, f @ np.cross(*t.T), atol=1.0e-13)
        with self.assertRaises(ValueError):
            s.numerator(X, np.zeros((3, 3)), 1)
        leaves, _, n = s.certify(X, field(1, [0, 0]), 1, limit=9)
        eq(n, 9)
        eq(set(dict(leaves).values()), {0})

    def test_bubble(self):
        c = field(3, [0, 1 / 3, 2 / 3, 1])
        pt = X.mean(0)

        def jet(a, x):
            return h.normalize(*h.raw(3, a, *h.basis(X, x)))

        close(s.center(X, c, pt, jet(c, pt)[0]), c)
        direction = np.array([0.0, 0.0, 1.0])
        a = s.center(X, c, pt, direction)
        close(jet(a, pt)[0], direction, atol=1e-14)
        close(jet(a, X)[1], jet(c, X)[1])
        close(jet(a, X / 2)[0], jet(c, X / 2)[0])
        for v in (a, c):
            pt = np.array([0.2, 0.4])
            fd = np.array(
                [
                    (jet(v, pt + r)[0] - jet(v, pt - r)[0]) / 2e-6
                    for r in np.eye(2) * 1e-6
                ]
            )
            close(fd.T, jet(v, pt)[1], atol=1.0e-9)
        with self.assertRaises(ValueError):
            s.center(X, c, pt, np.full(3, np.nan))
        tri = s.split([0, 1, 2], 3)
        xx = np.vstack([X, X.mean(0)])[tri]
        close(np.linalg.det(xx[:, 1:] - xx[:, :1]), 1 / 3)
        bits = p.line(
            dict(x=xx, ok=np.ones(3, bool), why=np.array(["native"] * 3)),
            0,
            0.8,
            0.2,
        )
        close((bits.hi - bits.lo).sum(), 0.8)
        m = dict(
            x=np.array([X, X + [1, 0]]),
            ok=np.ones(2, bool),
            L=np.array([field(1, [0, 1]), field(1, [0, -1])]),
        )
        self.assertTrue(
            p.joins(m, pd.DataFrame(dict(face=[0, 1], hi=[1, 2])), 0, 1)[0][
                "flip"
            ]
        )
        eq(h.eligible(c[:3], [c], False)[0], False)

    def test_orders(self):
        f = pd.DataFrame(
            dict.fromkeys("a R D W gc mixed flag longest".split(), [1, 1, 1])
        )
        f["face"] = [3, 2, 1]
        f.loc[0, "W"] = np.nan
        for key, order in s.orders(f).items():
            eq(order, [3, 1, 2] if key == "W" else [1, 2, 3])


if __name__ == "__main__":
    unittest.main()
