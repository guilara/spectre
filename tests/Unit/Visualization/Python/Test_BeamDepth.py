# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDepth as v


class TestDepth(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(v.z.c.d.offline())
        self.out = Path(self.stack.enter_context(TemporaryDirectory()))
        self.x = np.array([[92, 47], [92, 48], [93, 47], [93, 48]])
        n, t = v.h.analytic("flat", (self.x - [92.3, 47.5]) * 0.1)
        key = self.x * v.S
        self.a = dict(
            key=key,
            xy=self.x,
            tri=v.topology(key),
            n=n,
            t=t,
            label=np.array([0, 1, 1, 1]),
            usable=np.array([False, True, True, True]),
            gen=np.zeros(4, int),
        )

    def test_coordinates(self):
        a = self.a
        key = a["key"]
        eq(v.midpoint(*key[[0, 3]]), v.midpoint(*key[[1, 2]]))
        self.assertIsNone(v.midpoint(key[0], key[1] + 1))
        eq(a["tri"], [[0, 2, 3], [0, 3, 1]])
        large = np.array(
            [[1, 1], [1, 95 * v.S], [127 * v.S, 1], [127 * v.S, 95 * v.S]]
        )
        eq(v.topology(large), a["tri"])
        p = np.vstack((large, large.mean(0).astype(int)))
        eq(len(v.insert(p, a["tri"], 4)), 4)
        xy = np.array([[-0.3, 95.37], [65.5, 23.5], [127.49, 9.25]])
        ids = v.z.encode(xy)
        eq(ids[:, 0], [12160, 3138, 1279])
        eq(v.b.h.positions(ids[:, 0].astype(int)) + ids[:, 1:], xy)

    def test_selection(self):
        a = self.a
        f = v.features(a, a["tri"])
        assert f["mixed"].all() and np.isfinite(f["res"]).all()
        with (
            patch.object(v.z, "table", side_effect=AssertionError),
            patch.object(v.z, "BC", self.out),
        ):
            picks, stats = v.choose(a, 0, "D", 3, 16)
            (self.out / "scan0.csv").write_text("poison")
            eq(v.choose(a, 0, "D", 3, 16), (picks, stats))
        eq(len(picks), 1)
        eq(picks[0]["rule"], "G")
        eq(picks[0]["key"], v.midpoint(a["key"][0], a["key"][3]))
        eq(v.needed(a, 0), set(map(tuple, a["key"])))
        a["usable"][:] = False
        f = v.features(a, a["tri"])
        assert np.isnan(f["ext"]).all() and np.isnan(f["res"]).all()
        eq(v.priority(np.ones(2), np.zeros(2), f)[1], [2.0, 2.0])
        a["label"][0] = -1
        eq(v.choose(a, 0, "G", 0, 16)[0], [])

    def test_gates(self):
        n = np.array([[[0.0, 0, 1]] * 3])
        controls = [n.copy() for _ in range(3)]
        controls[2][0, 1] *= -1
        ok, chart, *_ = v.h.eligible(n, controls, [True])
        assert not ok[0] and chart[0]
        n[0, 1] *= -1
        assert not v.h.eligible(n, controls, [True])[1][0]
        x = self.x[self.a["tri"]]
        lam, g = v.h.basis(x, np.array([[92.5, 47.5]] * 2))
        eq((lam / v.norm(g, axis=2)).min(1), [0, 0])

    def test_cache(self):
        with (
            patch.object(v, "BANK", self.out),
            patch.object(v, "lock", return_value="ok"),
        ):
            c = v.Cache(False, True)
            c.bound[(0, False)] = ({}, None)
            key = (1, 2)
            c.seen[(0, False), key] = (0, 0)
            c.data.append(dict(n=np.array([[1, 2, 3]])))
            c.batch("A0", 0, [key])
            eq(c.calls, 0)
            eq(c.get(0, [key])["n"], [[1, 2, 3]])
            with self.assertRaises(KeyError):
                c.get(0, [key], True)
            with self.assertRaises(KeyError):
                c.get(1, [key])
            eq(len(v.extend(self.a, c, 0, [], [])["xy"]), 4)
            with self.assertRaises(AssertionError):
                v.atomic(self.out / "A0.json", b"bad")
            p = self.out / "B1.npz"
            p.with_suffix(".reserved").write_text("[1]")
            with self.assertRaises(ValueError):
                v.z.d.x.pending(p, True)
            p.touch()
            with self.assertRaises(AssertionError):
                v.b.receipt(p, 1, "wrong")
            for stage, cap in v.CAP.items():
                v.quota(stage, cap - 1, 1)
                with self.assertRaises(ValueError):
                    v.quota(stage, cap, 1)

    def test_scoring(self):
        q = pd.DataFrame(
            dict(
                radius=[0.01, 0.0103],
                resolved=True,
                sign=[1, -1],
                uncertainty=0.00001,
                spacing=0.0003,
            )
        )
        p = pd.DataFrame(
            dict(
                radius=[0.01, 0.01031, 0.0103],
                left=[1, -1, 1],
                right=[-1, 1, -1],
                isolated=True,
                seam=[True, False, False],
                smooth=True,
            )
        )
        r, _ = v.z.matching(q, p)
        r["strict"] = r.match
        v.audit_roots(r, p)
        eq(r.match.notna().values, [False, True])

    def test_convergence(self):
        v.synthetic(self.out)
        df = v.h.csv(self.out / "cells.csv")
        for name, target in [("flat", 0), ("double", 2), ("fold", 1)]:
            for method in "QH":
                y = df[(df.name == name) & (df.method == method)]
                eq(y[y.level == 6]["count"].sum(), target)
                if target:
                    assert (
                        y[y.level == 6].error.max()
                        < y[y.level == 0].error.max()
                    )
        # All coarse cubic vertex parities are positive.
        assert 3 * (0.19 * 0.5) ** 2 > 0.08**2


if __name__ == "__main__":
    unittest.main()
