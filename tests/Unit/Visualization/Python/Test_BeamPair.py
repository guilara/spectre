# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamPair as p


class TestBeamPair(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(p.z.c.d.offline())
        self.out = Path(self.stack.enter_context(TemporaryDirectory()))
        self.stack.enter_context(patch.object(p, "R", self.out))

    def test_roles(self):
        with self.assertRaises(ValueError):
            p.model_rows(SimpleNamespace(role="B"), [])
        with self.assertRaises(ValueError):
            p.truth(SimpleNamespace(role="C"), [])
        with p.guard(), self.assertRaises(AssertionError):
            p.z.table("private")
        for role, cap in p.CAP.items():
            eq(p.limit(role, cap - 1, 1), 1)
            with self.assertRaises(ValueError):
                p.limit(role, cap, 1)
        with (
            patch.object(p, "digest", return_value="abc"),
            patch.object(p.d, "choose", side_effect=AssertionError),
        ):
            bank = p.Bank("C", False, True)
            bank.rows[10, (0, 0, 0)] = {"J": 1}
            eq(bank.query("hit", [[0, 0, 0]])["J"], [1])
            eq(bank.calls, 0)
            with self.assertRaises(KeyError):
                p.model_rows(bank, [[0, 0, 1]])
            self.assertFalse(p.Bank("B", False, True).rows)
            with self.assertRaises(ValueError):
                p.limit("C", 10240, 1)
            file = bank.root / "key.npz"
            file.with_suffix(".reserved").write_text("[1]")
            with self.assertRaises(ValueError):
                p.z.d.x.pending(file, True)

    def test_missing_cells(self):
        with patch.object(
            p, "constants", return_value=(15.0, 15.001, 0.001, 28.0)
        ):
            name, rt, tri = next(p.grid())
            enc = p.z.encode(p.screen(2, rt))
            bank = SimpleNamespace(role="C", rows={})
            for j, key in enumerate(map(tuple, enc)):
                bank.rows[10, key] = dict(
                    label=-1,
                    usable=False,
                    identity=[key[0], j, *key[1:]],
                    n=np.full(3, np.nan),
                    t=np.full((3, 2), np.nan),
                )
            rec = dict(rt=rt, tri=tri, key=enc)
            a, m, diag, _, _ = p.regular(bank, rec)
            eq(a["tri"], tri)
            self.assertTrue((diag.reason == "conflict").all())
            test = p.predict_profile(name, m, a, True)
            self.assertTrue(test.J.isna().all())
            self.assertTrue(test.parity.isna().all())

    def test_geometry(self):
        with patch.object(
            p, "constants", return_value=(15.0, 15.001, 0.001, 28.0)
        ):
            rt = p.mirrored()
            eq(len(rt), 187)
            eq(np.sort(rt[:, 1]), np.sort(-rt[:, 1]))
            eq(len(p.profile()), 1155)
            for name, rt, tri in p.grid():
                x = p.screen(2, rt)
                key = p.z.encode(x)
                eq(p.b.h.positions(key[:, 0].astype(int)) + key[:, 1:], x)
                dx = x[tri[:, 1:]] - x[tri[:, 0], None]
                assert (np.linalg.det(dx) > 0).all()
                close(
                    np.linalg.det(dx),
                    (0.001 / 2 ** int(name[-1])) ** 2,
                    rtol=1e-8,
                )
                X = rt[tri] - [15.0005, 0]
                m = dict(
                    x=X, ok=np.ones(len(X), bool), why=np.full(len(X), "native")
                )
                for s in [-1, 1]:
                    pieces = p.line(m, -0.00075, 0.00075, 0, s)
                    close((pieces.hi - pieces.lo).sum(), 0.0015, atol=1e-12)
        T = np.array([[1.0, 2.0], [0.0, 3.0], [0.0, 0.0]])
        w = p.directions(2)
        close(T @ w.T @ w, T, atol=1e-14)
        eq(round(np.linalg.det(w)), 1)

    def test_fields(self):
        x = np.linspace(-1, 1, 33)
        close(p.stencil(x * x, 1, x[1] - x[0])[1:-1], 2 * x[1:-1])
        eq(p.shift(0.02, -2), 0.01)
        for name, target in (("flat", 0), ("fold", 1), ("double", 2)):
            tri = np.array([[-0.125, -0.10], [0.125, -0.10], [0, 0.15]])
            n, t = p.h.analytic(name, tri)
            mesh = p.h.single(tri, n, t)
            if name == "fold":
                mesh["x"] = mesh["x"][:, :, ::-1]
            mesh["ok"] = np.array([True])
            mesh["why"] = np.array(["native"])
            interval = 0.07
            ev = p.events(mesh, p.line(mesh, -interval, interval, 0), 0, 3)
            eq(len(ev), target)
            if name == "double":
                assert (3 * interval**2 - 0.08**2) > 0
        mask = np.array([-1])
        eq(
            np.isnan(
                p.sample_map(mesh, np.array([[0.0, 0.0]]), mask, 2, 2)[0]
            ).all(),
            True,
        )

    def test_seam(self):
        # A shared edge with an exact fold and a transverse slope jump.
        x = np.array(
            [[[-1.0, 0], [1.0, 0], [0, 1]], [[-1.0, 0], [0, -1], [1.0, 0]]]
        )
        m = dict(x=x, ok=np.ones(2, bool), why=np.array(["native"] * 2))
        eq(p.line(m, -0.5, 0.5, 0, -1).face.iloc[0], 1)
        eq(p.line(m, -0.5, 0.5, 0, 1).face.iloc[0], 0)

        def classify(slope, ok):
            return p.seam_test(
                np.zeros((3, 2)),
                0.001,
                0.0,
                abs(1 - slope),
                [1e-4] * 3,
                0.0,
                ok,
            )

        eq(classify(1.0, True), "compatible")
        eq(classify(2.0, True), "derivative")
        eq(classify(-1.0, False), "unresolved")
        for scale in [1.0, 2.0, -1.0]:
            a, b = x.reshape(-1, 2).T
            k = np.repeat([1.0, scale], 3)
            f = np.c_[a * a, k * b, np.ones(6)]
            j = np.zeros((6, 3, 2))
            j[:, 0, 0] = 2 * a
            j[:, 1, 1] = k
            m["H"] = p.h.controls(x, f.reshape(2, 3, 3), j.reshape(2, 3, 3, 2))[
                2
            ]
            _, J, D = p.at(m, 3, np.array([0, 1]), np.array([0.0, 0.0]))
            close(J[:, 1, 1], [1, scale])
            close(D, 0, atol=1e-14)
            for side in [-1, 1]:
                ev = p.events(m, p.line(m, -0.5, 0.5, 0, side), 0, 3)
                eq(len(ev), 1)
                assert ev[0]["seam"]
                eq(ev[0]["right"], np.sign(scale) if side < 0 else 1)


if __name__ == "__main__":
    unittest.main()
