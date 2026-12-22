# Distributed under the MIT License.
# See LICENSE.txt for details.
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamCritical as z
from spectre.Visualization import BeamOracle as o


class TestCritical(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(z.c.d.offline())

    def test_oracle(self):
        masks = o.masks(
            np.array([0, 0, 1, 1]),
            np.array([1, 1, 0, 0]),
            np.array([1, 0, 1, 0]),
        )
        eq(np.stack(masks), np.eye(3, 4))
        with self.assertRaises(AssertionError):
            o.masks(np.array([0]), np.array([1]), np.array([-1]))
        colors = np.array([1.0, 1.0, 0.0, 0.0])
        colors[masks[1]] = 0
        eq(colors, [1, 0, 0, 0])
        loss = np.arange(8.0) ** 2
        close(o.shapley(loss).sum(), -49.0)
        close(o.shapley(loss), [-7.0, -14.0, -28.0])
        u = np.tile([-1.0, 1.0], 4).reshape(1, 8, 1)
        close(o.e.pseudo(u, u).mean(), -1 / 7)

    def test_cuts(self):
        for k in range(8):
            grid = z.uniform(k)
            self.assertLessEqual(np.diff(grid).max(), 0.25 + 1e-13)
            p = z.radial(k, grid)
            ids = z.encode(p)
            close(p, z.b.h.positions(ids[:, 0].astype(int)) + ids[:, 1:])
        eq(z.encode(np.array([[0.5, 0.5]])), [[129, -0.5, -0.5]])
        for spin in z.SPINS:
            close(
                z.camera(60, spin).geometry()[0],
                [np.hypot(50, spin) * np.sin(np.pi / 3), 0, 25],
            )
        with self.assertRaises(AssertionError):
            z.rt.initialize()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.h5"
            z.b.reserve(path, 1, 1, "key")
            with self.assertRaises(ValueError):
                z.d.x.pending(path, True)
            path.touch()
            self.assertFalse(z.d.x.pending(path, True))
            with self.assertRaises(ValueError):
                z.d.x.pending(path, False)

    def test_analytic(self):
        # Exact flat sky exponential map and reversed orientation.
        t = np.array([0.0, 0.1, 0.2])
        n = np.stack([np.sin(t), np.zeros(3), np.cos(t)], 1)
        s = np.stack([np.cos(t), np.zeros(3), -np.sin(t)], 1)
        S = np.stack([s, np.tile([0.0, 1.0, 0.0], (3, 1))], 2)
        for sign in [-1, 1]:
            mat = S.copy()
            mat[:, :, 0] *= sign
            data = dict(
                visibility=np.ones(3),
                BeamValid=np.ones(3),
                SkyJacobian=mat,
                PixelJacobian=np.tile(np.eye(2), (3, 1, 1)),
                SkyDirection=n,
                State=np.c_[n, -n],
                AngularDeterminant=sign * np.ones(3),
                BeamReason=t,
                RayStatus=t,
                Time=t,
            )
            data["visibility"][1] = -1
            result = z.measures(z.pd.DataFrame(dict(radius=t)), data)
            close(result.D.to_numpy(), [sign, np.nan, sign])
        # Schwarzschild null radial potential at the double root.
        impact = 3 * np.sqrt(3)
        potential = lambda u: 1 - impact**2 * (1 - 2 / u) / u**2
        close(potential(3.0), 0, atol=1e-14)
        self.assertGreater(min(potential(2.9), potential(3.1)), 0)
        x = np.linspace(-1, 1, 1001)
        eps = 0.2
        y = 3 * x * x - eps**2
        eq(len(z.changes(y[[0, -1]])), 0)
        close(
            x[z.changes(y)], [-eps / np.sqrt(3), eps / np.sqrt(3)], atol=0.002
        )
        eq(len(z.changes(x * x + 1e-18)), 0)
        eq(len(z.changes(np.array([1.0, np.nan, -1.0]))), 0)

    def test_piecewise(self):
        n = np.tile([0.0, 0.0, 1.0], (4, 1))
        T = np.tile(np.eye(3, 2), (4, 1, 1))
        offsets = np.column_stack([[0.0, 0.5, np.pi, 4.0], np.zeros(4)])
        direction, jac, det = z.exponential(n, T, offsets)
        close(det, np.sinc(offsets[:, 0] / np.pi), atol=2.0e-15)
        close(jac[0], T[0])
        close(direction[2], [0.0, 0.0, -1.0], atol=2.0e-15)
        for i, h in enumerate(np.eye(2) * 1.0e-6):
            plus = z.exponential(n, T, offsets + h)[0]
            minus = z.exponential(n, T, offsets - h)[0]
            close((plus - minus) / 2.0e-6, jac[:, :, i], atol=1.0e-9)
        eq(z.jump_kind([True, True], [1, 1], np.pi), "jump")
        eq(z.jump_kind([False, True], [0, 1], np.nan), "visibility")
        eq(z.jump_kind([False, True], [1, 1], np.nan), "unavailable")
        eps = 0.2
        x = np.array(sorted(z.zeros(3.0, 0.0, -(eps**2))))
        close(x, [-eps / np.sqrt(3), eps / np.sqrt(3)])
        q = z.pd.DataFrame(
            dict(radius=x, resolved=True, sign=[1, -1], uncertainty=1e-5)
        )
        ring = z.pd.DataFrame(
            dict(
                radius=x + 0.001,
                left=[1, -1],
                right=[-1, 1],
                isolated=True,
                seam=[True, False],
            )
        )
        roots, other = z.matching(q, ring)
        eq(roots.match.notna().to_numpy(), [False, True])
        eq(other.match.notna().to_numpy(), [False, True])
        close(z.zeros(1.0, -2.0, 1.0), [1.0, 1.0])


if __name__ == "__main__":
    unittest.main()
