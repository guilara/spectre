# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamJoint as j


class TestJoint(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(j.z.c.d.offline())
        self.out = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))

    def test_design(self):
        design = list(itertools.product(j.CASES, j.TOLS))
        eq(len(set(design)), 60)
        eq(10 ** np.diff(j.TOLS), [100, 100, 10, 10])
        with patch.object(
            j.p, "constants", return_value=(15.0, 15.001, 0.001, 28.0)
        ):
            meshes = {
                name: (rt, tri)
                for name, rt, tri in j.p.grid()
                if name in j.CASES
            }
            baseline = {
                name: j.e.a.digest(dict(x=a, tri=b))
                for name, (a, b) in meshes.items()
            }
            for name, t in reversed(design):
                x, tri = meshes[name]
                eq(j.e.a.digest(dict(x=x, tri=tri)), baseline[name])
                W = j.p.directions(2)
                T = np.arange(6.0).reshape(3, 2)
                close(T @ W.T @ W, T, atol=1.0e-14)
                physical = j.p.screen(2, x)
                assert (
                    np.linalg.det(
                        physical[tri[:, 1:]] - physical[tri[:, 0], None]
                    )
                    > 0
                ).all()

    def test_roles(self):
        with (
            patch.object(j, "N", self.out),
            patch.object(j, "archive", return_value={}),
            patch.object(j, "verify_lock", return_value="test"),
        ):
            a, b = map(j.Store, ["D", "R"])
            self.assertNotEqual(a.root, b.root)
            with self.assertRaises(ValueError):
                j.limits("D", 10240, 1)
            with self.assertRaises(ValueError):
                j.limits("R", 8448, 1)
            with self.assertRaises(FileNotFoundError):
                j.load_bank(10)
            f = a.root / "rows10.npz"
            j.seal(f.with_suffix(".seal"), "wrong")
            f.write_bytes(b"bad")
            with self.assertRaises(AssertionError):
                j.load_bank(10)
            with self.assertRaises(AssertionError):
                j.seal(f.with_suffix(".seal"), "other build")
            file = a.root / "batch.npz"
            j.b.reserve(file, 1, 1, "proof")
            with self.assertRaises(ValueError):
                j.z.d.x.pending(file, True)
            file.write_bytes(b"data")
            self.assertFalse(j.z.d.x.pending(file, True))
            with self.assertRaises(ValueError):
                j.z.d.x.pending(file, False)
            eq(a.new, 0)
        with j.p.guard(), self.assertRaises(AssertionError):
            j.z.table("reference2")

    def test_residuals(self):
        rng = np.random.default_rng(33)
        for shape in [(9, 3), (9, 3, 2), (9, 1)]:
            a, b, c, d = rng.normal(size=(4, *shape))
            eq(j.decompose(a, a, a), np.zeros((9, 4)))
            close(j.decompose(a, b, c)[:, 3], j.decompose(a, d, c)[:, 3])
        v = rng.normal(size=(9, 2, 3))
        t = rng.normal(size=(9, 2, 3, 2))
        edge = rng.normal(size=(9, 2))
        eq(j.edge_change(v - v, t - t, edge)[0], np.zeros((9, 3)))
        close(j.edge_change(v, t, edge)[0], j.residual(v, t, edge))
        close(j.edge_change(v * 0 + 1, 0 * t, edge)[0], 0)
        x = np.array([0.1, 1.0, 100.0])
        y = np.array([0.2, 2.0, np.nan])
        w = j.weights(3)
        ok = j.intersect(
            np.isfinite(x), np.isfinite(y), np.ones(3, bool), np.ones(3, bool)
        )
        assert j.stats(y, w, ok)[0] < j.stats(x, w, np.isfinite(x))[0]
        assert j.stats(y, w, ok)[0] > j.stats(x, w, ok)[0]
        assert np.isnan(j.stats(y, w, ~np.isfinite(x))[0])
        eq(j.merge_wrong([(0, 1), (1, 2), (3, 4)]), [(0, 2), (3, 4)])

    def test_excursion_count_and_length(self):
        grid = (np.arange(65536) + 0.5) / 65536
        for n in (4, 8, 16, 32):
            # n wrong intervals of width 1/n squared inside a unit interval.
            u = (grid * n) % 1
            wrong = (u - 0.5) ** 2 < (0.5 / n) ** 2
            eq(np.sum(wrong & ~np.roll(wrong, 1)), n)
            close(wrong.mean(), 1 / n)

    def test_analytic(self):
        with patch.object(j.h, "normalize", j.d.normalize):
            j.synthetic(self.out)
        noise = j.csv(self.out / "noise.csv")
        close(noise.cubic, 0.5)
        close(noise.loc[noise["mode"] == "common", "rate"], 0)
        close(noise.loc[noise["mode"] == "slope", "rate"], np.sqrt(3) * 1.0e-7)
        close(
            np.diff(np.log2(noise.loc[noise["mode"] == "independent", "rate"])),
            1,
        )
        cells = j.csv(self.out / "cells.csv")
        eq(cells.loc[cells.name == "flat", "count"].sum(), 0)
        for name, count in [("double", 2), ("fold", 1)]:
            sub = cells[(cells.name == name) & (cells.level == 6)]
            for method in "QH":
                eq(sub.loc[sub.method == method, "count"].sum(), count)
        s = np.linspace(0, 1, 401)
        n = np.c_[
            np.sin(4 * np.pi * s), np.cos(4 * np.pi * s), np.zeros(len(s))
        ]
        close(j.e.angle(n[1:], n[:-1]).sum(), 4 * np.pi)
        close(j.e.angle(n[0], n[-1]), 0, atol=1.0e-14)


if __name__ == "__main__":
    unittest.main()
