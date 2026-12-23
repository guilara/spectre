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

    def test_stale_receipt(self):
        root = self.out
        with patch.multiple(j, N=root, R=root):
            (root / "D").mkdir()
            (root / "schedule").write_text("{}")
            (root / "lock").write_text("bad " + str(root / "schedule"))
            with self.assertRaises(AssertionError):
                j.run(False)
            f = root / "D/10_base.npz"
            np.savez(f, identity=np.zeros((1, 4)))
            f.with_suffix(".json").write_text('{"ids":[[0,0,0,0]]}')
            f.with_suffix(".receipt").write_text('{"count":2}')
            with (
                patch.object(j.b, "receipt"),
                self.assertRaises(AssertionError),
            ):
                j.ledger()

    def test_masked_plot(self):
        import matplotlib.pyplot as plt
        from matplotlib.figure import Figure

        root = self.out
        values = dict.fromkeys(
            "betweenextras Iextras fixedlower fixedpeak T J angle weak".split(),
            1.0,
        )
        j.table(
            root / "summary.csv",
            [
                dict(
                    values,
                    case="M010",
                    method="Q",
                    ref=12,
                    tol=10,
                    level=0,
                    native=0.25,
                    mass=0.0,
                )
            ],
        )
        with (
            plt.rc_context(),
            patch.object(j, "N", root),
            patch.object(j.p, "constants", return_value=(1, 2, 1, 1)),
            patch.object(
                Figure,
                "savefig",
                autospec=True,
                side_effect=OSError("disk full"),
            ) as save,
        ):
            with self.assertRaisesRegex(OSError, "disk full"):
                j.plots()
            fig = save.call_args.args[0]
            plt.close(fig)
            eq(fig.axes[0].images[0].get_array()[0, 0], 0.25)
            self.assertTrue(
                np.ma.is_masked(fig.axes[2].images[0].get_array()[0, 0])
            )

    def test_synthetic_mesh(self):
        root = self.out
        self.stack.enter_context(
            patch.multiple(j, N=root, R=root, CASES=["M010"], TOLS=[11, 12])
        )
        self.stack.enter_context(patch.object(j.p, "R", root))
        self.stack.enter_context(patch.object(j.z, "BC", root))
        delta = 0.16 / np.sqrt(3.0)
        anchors = 2 + np.array([-0.5, 0.5]) * delta
        j.table(root / "anchor2.csv", dict(radius=anchors, uncertainty=1.0e-10))
        j.table(root / "anchor0.csv", dict(radius=[1.0]))
        j.table(root / "Bbrackets.csv", dict(center=anchors))
        j.table(
            root / "reference2.csv",
            dict(
                radius=anchors,
                sign=[-1, 1],
                k=3,
                resolved=True,
                uncertainty=1.0e-10,
            ),
        )
        self.stack.enter_context(
            patch.object(
                j.z,
                "geometry",
                return_value=j.pd.DataFrame(dict(radius=np.ones(4))),
            )
        )
        rt = np.array(
            list(itertools.product([-1.0, 0.0, 1.0], [-0.4, 0.6]))
        ) * delta + [2.0, 0.0]
        keys = j.z.encode(j.p.screen(2, rt))
        ids = np.c_[keys[:, 0], np.arange(6), keys[:, 1:]]
        tri = [[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3]]
        j.seal(root / "plan", dict(M010=dict(key=keys, rt=rt, tri=tri)))
        j.seal(root / "schedule", dict(D=ids))
        (root / "D").mkdir()
        (root / "R").mkdir()
        n, t = j.h.analytic("double", rt - [2.0, 0.0])
        n[:, 0] *= -1
        t[:, 0] *= -1
        profile = j.p.profile()
        ref, rate = j.h.analytic("double", profile - [2.0, 0.0])
        ref[:, 0] *= -1
        rate[:, 0] *= -1
        df = j.p.vectors(ref, rate @ j.p.directions(2)).assign(
            r=profile[:, 0], t=profile[:, 1], usable=True
        )
        for tol in j.TOLS:
            file = root / f"D/rows{tol}.npz"
            np.savez(
                file,
                identity=ids,
                n=n,
                t=t @ j.p.directions(2),
                usable=np.ones(6, bool),
                label=np.ones(6, int),
                status=np.zeros(6),
                time=np.ones(6),
                angular=np.ones(6),
                reliable=np.ones(6, bool),
                J=j.h.dot(n, np.cross(*t.transpose(2, 0, 1))),
            )
            j.seal(file.with_suffix(".seal"), j.b.sha(file))
            j.table(root / f"R/profile{tol}.csv", df)
            j.table(
                root / f"R/roots{tol}.csv",
                dict(
                    center=anchors,
                    lo=anchors - 1.0e-10,
                    hi=anchors + 1.0e-10,
                    half=1.0e-10,
                    left=[-1, 1],
                ),
            )
        for tol in j.TOLS:
            j.build(tol)
            j.sign_parts(tol)
            with self.assertRaises(AssertionError):
                j.domains(tol)
            eq(j.csv(j.folder(tol) / "Cpairs.csv").strict.values, [0, 2, 2])
            signs = j.csv(j.folder(tol) / "segments.csv")
            eq(signs.groupby("method").size().values, [6, 4, 6])
            folder = j.folder(tol)
            eq(len(j.csv(folder / "edges.csv")), 9)
            close(j.csv(folder / "nodal.csv").angle, 0, atol=1.0e-12)
            eq(j.csv(folder / "Cpairs.csv").native.values, np.ones(3))
        j.precision()
        close(j.csv(root / "precision.csv").J, 0, atol=1.0e-12)
        j.contrasts()
        close(j.csv(root / "paired.csv").change, 0, atol=1.0e-14)
        j.edge_analysis()
        eq(j.csv(root / "edgeChanges.csv").closure.values, 0)
        j.locality()
        j.table(root / "cost.csv", dict(case=["M010"], tol=11))
        folder = j.folder(11)
        j.table(folder / "domains.csv", [dict(case="M010", method="L", ref=12)])
        pairs = j.csv(folder / "Cpairs.csv")
        pairs.loc[0, "strict"] = 99
        pairs.to_csv(folder / "Cpairs.csv", index=False)
        with self.assertRaises(AssertionError):
            j.summary()

        mid = profile[:768].copy()
        mid[:, 0] += delta / 1024
        ref, rate = j.h.analytic("double", mid - [2.0, 0.0])
        ref[:, 0] *= -1
        rate[:, 0] *= -1
        half = j.p.vectors(ref, rate @ j.p.directions(2)).assign(
            r=mid[:, 0], t=mid[:, 1], usable=True
        )
        j.table(root / "R/mid12.csv", half)
        j.table(root / "R/mid11.csv", half.iloc[::4])
        j.reference_checks()
        # The two exact roots interrupt adjacent reliable sign pairs.
        eq(df.parity.iloc[:769].isna().sum(), 2)
        eq(j.csv(root / "travel.csv").flips.values, 0)
        eq(len(j.csv(root / "faceError.csv")), 4 * 769)
        close(
            j.csv(root / "metrics.csv").query("support == 'available'").mass,
            1.0,
        )

    def test_root_tracking(self):
        with patch.multiple(j, N=self.out, TOLS=[10, 12], CASES=["A"]):
            for t, r in [(10, [3.0, 2.0, 1.0]), (12, [4.0, 1.25])]:
                j.folder(t).mkdir()
                j.table(
                    j.folder(t) / "Cevents.csv",
                    dict(
                        case="A",
                        method="H",
                        extra=True,
                        face=np.array(r).astype(int) % 2,
                        left=1,
                        radius=r,
                    ),
                )
            j.tracking()
            rows = j.csv(self.out / "tracking.csv")
            eq(rows.old.values, [1.0, 2.0, 3.0])
            eq(rows.unique.values, [False, True, False])
            eq(rows["shift"].values, [np.nan, 2.0, np.nan])

    def test_priority_root(self):
        from unittest.mock import Mock

        bank = Mock(root=self.out, used=0)
        n, t = j.h.analytic("flat", np.zeros((3, 2)))
        bank.request.return_value = dict(
            n=n,
            t=t,
            usable=np.ones(3, bool),
            label=1,
            time=0,
            angular=1,
            status=0,
            J=np.array([1.0, -1.0, 1.0]),
            reliable=np.ones(3, bool),
        )
        bank.sample.return_value = dict(reliable=[False, False])
        with (
            patch.object(
                j.p, "profile", return_value=np.c_[[0.0, 1.0, 2.0], np.zeros(3)]
            ),
            patch.object(
                j.p, "constants", return_value=(1.0, 1.25, 0.25, 1.125)
            ),
        ):
            j.reference(bank, 10, {"R": []})
        eq(bank.sample.call_args.args[2], [[1.5, 0], [0.5, 0]])
        eq(j.csv(self.out / "roots10.csv").left.isna().values, True)

    def test_control_exit(self):
        with patch.object(j, "N", self.out):
            (self.out / "verify.exit").write_text("2")
            with self.assertRaises(AssertionError):
                j.control()

    def test_reference_intervals(self):
        with patch.multiple(j, N=self.out, R=self.out):
            (self.out / "R").mkdir()
            radii = np.arange(769.0)
            j.table(
                self.out / "R/profile10.csv",
                dict(
                    r=radii, parity=np.where(radii > 1, -1, 1), J=3 - 2 * radii
                ),
            )
            j.table(
                self.out / "R/roots10.csv",
                [dict(center=1.5, lo=1.4, hi=1.6, left=1)],
            )
            close(
                j.reference_parts(10),
                [[0, 1.4, 1], [1.4, 1.6, np.nan], [1.6, 768, -1]],
            )
            j.table(self.out / "brackets.csv", [dict(center=1.5)])
            j.table(
                self.out / "Bordinary.csv",
                [dict(setting=1, radius=1.25, det3=0.4, screen=0.5, fd=True)],
            )
            j.probes()
            q = j.csv(self.out / "ordinary.csv")
            close(q[["offset", "newInterpolated"]].values, [[0.25, 0.5]])

    def test_sentinel(self):
        with patch.multiple(j, N=self.out, R=self.out):
            (self.out / "lock").write_text("")
            store = j.Store("R")
            rt = np.array([[0.25, 0.0]])
            keys = j.z.encode(j.p.screen(2, rt))
            ids = np.c_[keys[:, 0], 8000000, keys[:, 1:]]
            data = dict(
                identity=ids,
                SkyDirection=np.array([[0.0, 0.0, 1.0]]),
                State=np.array([[0.0, 0.0, 0.0, 0.0, 0.0, -1.0]]),
                SkyJacobian=np.eye(3, 2)[None, :, :],
                PixelJacobian=np.eye(2)[None, :, :],
                AngularDeterminant=np.ones(1),
                Time=np.ones(1),
                RayStatus=np.array([j.z.v.ESCAPED]),
                BeamValid=np.ones(1),
                CentralValid=np.ones(1),
                BeamReason=np.zeros(1),
            )
            key = (10, j.key(ids[0]))
            store.solver[10] = ("flat", None)
            store.hist[key] = (ids[0], "flat", data, 0)
            store.rows[key] = j.take(data, 0)
            store.sentinel(ids)
            self.assertTrue(store.reuse)
            store.rows.clear()
            eq(
                store.sample("dup", 10, np.repeat(rt, 2, axis=0), 0)["J"],
                [1, 1],
            )
            eq(
                [store.log[-1][k] for k in ("logical", "hit", "cache", "new")],
                [2, 1, 1, 0],
            )
            store.rows[key]["Time"] = 3.0
            with patch.object(j, "table") as table:
                store.sentinel(ids)
                self.assertFalse(table.call_args.args[1][0]["Time"])
            self.assertFalse(store.reuse)

    def test_angular_integral(self):
        xy = np.array([[-1.0, -1.0], [1.0, -1.0], [0.0, 1.0]])
        m = j.h.single(
            xy, np.c_[xy, np.ones(3)], np.tile(np.eye(3, 2), (3, 1, 1))
        )
        a = j.area_stats(m, 1, 0, -0.5, 0.5)
        close(
            [a["peak"], a["integral"], a["travel"]],
            [1, 1 / np.sqrt(1.25), 2 * np.arctan(0.5)],
        )
        with patch.object(
            j.p, "constants", return_value=(0.0, 10.0, 10.0, 5.0)
        ):
            q = j.pd.DataFrame(
                dict(pair=True, inner=[0.0, 1.0, 2.0], outer=[5.0, 6.0, 7.0])
            )
            self.assertTrue(j.stable(q))
            q.loc[2, "inner"] = np.nextafter(2.0, 3.0)
            self.assertFalse(j.stable(q))

    def test_sealed_profiles(self):
        import json

        with patch.object(j, "N", self.out), patch.object(j.p, "R", self.out):
            (self.out / "plan").write_text(
                json.dumps({key: i for i, key in enumerate(j.CASES)})
            )
            eq(j.grid()["M115"], 11)
            (self.out / "R").mkdir()
            (self.out / "R/profile10.csv").write_text("J\n-3\n")
            folder = self.out / "tol10/Cmodel"
            folder.mkdir(parents=True)
            path = folder / "M115profile.csv"
            path.write_text("method,J\nQ,3\nH,-2\n")
            eq(j.refdata(10).J.values, [-3])
            eq(j.modeldata(10, "M115", "H").J.values, [-2])
            j.record(folder)
            eq(
                json.loads((folder / "index").read_text()),
                {path.name: j.b.sha(path)},
            )
            (self.out / "lock").write_text(j.b.sha(path) + " " + str(path))
            eq(j.verify_lock(), j.b.sha(self.out / "lock"))
            path.write_text("changed")
            with self.assertRaises(AssertionError):
                j.verify_lock()

    def test_weak_direction(self):
        import pandas as pd

        ref = pd.DataFrame(
            [
                dict(
                    n0=0.0,
                    n1=0.0,
                    n2=1.0,
                    Tx0=4.0,
                    Ty0=0.0,
                    Tx1=0.0,
                    Ty1=0.01,
                    Tx2=0.0,
                    Ty2=0.0,
                    J=0.04,
                    s1=4.0,
                    s2=0.01,
                    parity=1,
                )
            ]
        )
        other = ref.assign(Ty1=-0.01, J=-0.04, parity=-1)
        errors = j.errors(other, ref)
        close(
            [
                errors[k][0]
                for k in ("angle", "T", "scaledJ", "weakSigned", "wrong")
            ],
            [0, 0.02, 0.005, -0.02, 1],
        )
        self.assertTrue(
            np.isnan(
                j.weak(np.array([np.eye(2), np.diag([1.0, 1.0e-14])]))
            ).all()
        )
        ids = np.array([[129, 2, 0.25, -0.5], [2, 1, 0.0, 0.5]])
        eq(j.key(ids[0]), (129, 0.25, -0.5))
        eq(j.coords(ids), [[1.25, 0.5], [2.0, 0.5]])
        eq(j.take(dict(ids=ids), 1)["ids"], ids[1])
        with patch.object(j.p, "constants", return_value=(2.0, 5.0, 3.0, 0.0)):
            eq(j.bounds(), (2.0, 5.0, 3.0, 3.5))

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

    def test_dense_parity(self):
        root = self.out
        self.stack.enter_context(patch.multiple(j, N=root, TOLS=[12]))
        self.stack.enter_context(
            patch.object(j.p, "constants", return_value=(1.0, 2.0, 1.0, 1.5))
        )
        (root / "R").mkdir()
        j.table(
            root / "R/profile12.csv",
            dict(r=np.linspace(0.75, 2.25, 769), parity=-1.0),
        )
        j.table(root / "R/roots12.csv", dict(center=[0.0]))
        folder = j.folder(12)
        folder.mkdir()
        cases = ["M015", "M115"]
        j.table(
            folder / "domains.csv",
            [
                dict(
                    case=c,
                    method=m,
                    ref=12,
                    domain="fixed",
                    lower=1.0,
                    excursions=1,
                )
                for c in cases
                for m in "QH"
            ],
        )
        rt = np.array([[-0.5, -1.0], [3.5, -1.0], [1.5, 2.0]])
        keys = j.z.encode(j.p.screen(2, rt))
        plan = {c: dict(rt=rt, key=keys, tri=[[0, 1, 2]]) for c in cases}
        n, t = j.h.analytic("flat", (rt - [1.5, 0.0]) * 0.01)
        rows = {
            (10, tuple(key)): dict(
                n=n[i],
                t=t[i] @ j.p.directions(2) * 0.01,
                identity=[key[0], i, *key[1:]],
                usable=True,
                label=1,
            )
            for i, key in enumerate(keys)
        }
        bank = j.SimpleNamespace(role="C", rows=rows)
        with (
            patch.object(j, "CASES", cases),
            patch.object(j.p, "read_plan", return_value=plan),
            patch.object(j, "load_bank", return_value=bank),
        ):
            j.dense_check()
        eq(j.csv(root / "dense.csv").wrong.values, np.ones(4))

    def test_common_intervals(self):
        w = j.weights(3)
        close(w, [0.25, 0.5, 0.25])
        mask = j.intersect([True, True, False], [False, True, True])
        eq(mask, [False, True, False])
        close(j.stats(np.array([1.0, 3.0, 9.0]), w, mask), [3] * 4)
        eq(
            j.cut_parts(0, 1, np.array([1, 0, 0.5, 0.5, 2])),
            [(0, 0.5), (0.5, 1)],
        )
        path = self.out / "donors/C"
        path.mkdir(parents=True)
        np.savez(path / "batch.npz", identity=[[0, 0, 0, 0]])
        (path / "batch.json").write_text('{"role":"B"}')
        with patch.object(j, "R", self.out), self.assertRaises(AssertionError):
            j.archive("D")

    def test_model_order(self):
        from unittest.mock import Mock, call

        workflow = Mock()
        original = j.h.normalize
        with (
            patch.multiple(
                j, TOLS=[8, 12], build=workflow.build, sign_parts=workflow.signs
            ),
            self.assertRaises(KeyError),
        ):
            j.main(["models", "invalid"])
        self.assertEqual(
            workflow.mock_calls,
            [call.build(8), call.signs(8), call.build(12), call.signs(12)],
        )
        self.assertIs(j.h.normalize, original)

    def test_profile_zoom(self):
        import matplotlib.pyplot as plt
        from matplotlib.figure import Figure

        j.table(
            self.out / "tracking.csv",
            dict(
                case="M115", method="H", tol=[10, 11, 12], tight=[3.0, 3.0, 3.2]
            ),
        )
        ref = j.pd.DataFrame(dict(r=[2.0, 4.0], J=[7.0, -3.0]))
        with (
            patch.multiple(j, N=self.out, TOLS=[]),
            patch.object(j, "bounds", return_value=(2.0, 4.0, 2.0, 3.0)),
            patch.object(j, "refdata", return_value=ref),
            patch.object(Figure, "savefig", autospec=True) as saved,
        ):
            j.profiles_plot(plt, self.out)
        eq(
            [c.args[1].name for c in saved.call_args_list],
            ["profile01.png", "profile11.png"],
        )
        for item in saved.call_args_list:
            axes = item.args[0].axes
            close(axes[0].lines[0].get_xdata(), [0.0, 1.0])
            eq(axes[0].lines[0].get_ydata(), [7.0, -3.0])
            close(axes[-1].get_xlim(), [0.48, 0.52])
            self.assertEqual(axes[1].get_ylabel(), "H   /   J (sr/px²)")
            self.assertEqual(axes[0].get_yscale(), "symlog")
            self.assertFalse(plt.fignum_exists(item.args[0].number))


if __name__ == "__main__":
    unittest.main()
