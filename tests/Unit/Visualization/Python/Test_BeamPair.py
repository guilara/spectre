# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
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

    def test_plot_units(self):
        import matplotlib.pyplot as plt
        from matplotlib.figure import Figure

        p.table(
            self.out / "anchor2.csv", dict(radius=[2.0, 2.5], uncertainty=0.01)
        )
        p.table(self.out / "anchor0.csv", dict(radius=[1.0]))
        row = dict(
            case="B0G_1536",
            method="Q",
            side=-1,
            t=-0.01,
            residual=-2.0e-6,
            width=0.2,
            split=0.3,
            relative=0.4,
        )
        for name in ("Doffsets", "Dscore"):
            p.table(self.out / (name + ".csv"), [row])
        with (
            plt.rc_context(),
            patch.object(
                Figure, "savefig", autospec=True, side_effect=OSError("plot")
            ) as plot,
        ):
            with self.assertRaisesRegex(OSError, "plot"):
                p.figures()
            fig = plot.call_args.args[0]
            plt.close(fig)
            close(fig.axes[2].lines[0].get_ydata(), [-2.0])
            vals = dict.fromkeys(
                "n0 n1 n2 errorangle J s1 s2 ratio parity slope1 slope4 errorT"
                " errorscaledJ".split(),
                1.0,
            )
            df = p.pd.DataFrame(
                [
                    dict(vals, method=k, r=r, face=i, seam=False, radius=r)
                    for k in "QH"
                    for i, r in enumerate([2.0, 2.5])
                ]
            )
            ref = df.iloc[:2]
            with self.assertRaisesRegex(OSError, "plot"):
                p.profile_plot(self.out, "axes", df, ref, df, df.iloc[:0], ref)
            fig = plot.call_args.args[0]
            plt.close(fig)
            axis = fig.axes[0].child_axes[0]
            close(axis._functions[0](0.25), 2.125)
            close(axis._functions[1](2.375), 0.75)
            eq(fig.axes[0].lines[1].get_ydata(), [1.0, np.nan])

    def test_stale_sources(self):
        (self.out / "lock").write_text("old " + str(self.out / "lock"))
        with patch.object(p, "U", self.out):
            for action in (p.B_truth, p.references, p.seam_audit, p.account):
                with self.assertRaises(AssertionError):
                    action()
            with self.assertRaises(AssertionError):
                p.models("C")
            (self.out / "plan").write_text("{}")
            p.table(self.out / "anchor2.csv", dict(radius=[1.0, 2.0]))
            p.table(self.out / "anchor0.csv", dict(radius=[1.0]))
            with patch.multiple(p.d, ROOT=self.out, BANK=self.out / "bank"):
                with self.assertRaises(AssertionError):
                    p.A_models(self.out, None)
                folder = self.out / "B0G_0"
                folder.mkdir()
                (folder / "seal").write_text('{"data":"stale"}')
                with self.assertRaises(AssertionError):
                    p.D_models(self.out, None)

    def test_cold_mismatch(self):
        for role, action in [
            ("C", p.pair_score),
            ("A", p.auditA),
            ("D", p.auditD),
        ]:
            for suffix in ("model", "cold"):
                folder = self.out / (role + suffix)
                folder.mkdir()
                (folder / "index").write_text(suffix)
            with self.assertRaises(AssertionError):
                action()
        with self.assertRaises(AssertionError):
            p.compare_profiles("C")

    def test_conservation(self):
        for name in ("verify", "cold"):
            (self.out / (name + ".exit")).write_text("1")
        for call in (p.controls, p.plan):
            with self.assertRaises(AssertionError):
                call()
        p.table(
            self.out / "Aevents.csv",
            dict(
                case=["a"],
                method=["H"],
                smooth=[True],
                match=[1],
                classification=["match"],
            ),
        )
        p.table(
            self.out / "Acounts.csv",
            dict(
                case=["a"], method=["H"], strict=[1], smoothExtra=[0], miss=[2]
            ),
        )
        with self.assertRaises(AssertionError):
            p.conservation()

    def test_campaign_sites(self):
        from unittest.mock import Mock

        bank = Mock(root=self.out, used=0, calls=0, log=[dict(tag="sites")])
        (self.out / "plan").write_text('{"C":[2,1],"D":[3]}')
        with patch.object(p, "Bank", return_value=bank):
            p.campaign("C", False, True)
        bank.query.assert_called_once_with("sites", [2, 1])
        eq(p.csv(self.out / "requests.csv").tag.tolist(), ["sites"])

    def test_sparse_donors(self):
        xy = np.array([[92, 47], [92, 48], [93, 47], [93, 48]])
        ids = np.c_[xy[:, 0] + 128 * xy[:, 1], np.zeros(4, int)]
        key = xy * p.d.S
        a = dict(
            key=key,
            tri=p.d.topology(key),
            xy=xy,
            ids=ids,
            offset=np.zeros((4, 2)),
            n=np.tile([0.0, 0.0, 1.0], (4, 1)),
            t=np.tile(np.eye(3, 2), (4, 1, 1)),
            usable=np.ones(4, bool),
            label=np.ones(4, int),
        )
        with (
            patch.object(p.d, "ROOT", self.out),
            patch.object(p, "U", self.out),
        ):
            (self.out / "B0G_0").mkdir()
            folder = self.out / "B0G_0"
            np.savez(folder / "donors.npz", **a)
            p.seal(folder / "seal", p.h.digest(folder))
            (self.out / "anchor2.csv").write_text("radius\n1\n2\n")
            (self.out / "anchor0.csv").write_text("radius\n29\n")
            idx, keys = p.support("B0G_0")
            eq(idx, [0, 1, 2, 3])
            eq(keys[:, 0], ids[:, 0])
            eq(p.prior(0), [])
            rec = dict(ids=[1], key=[keys[1]])
            p.seal(self.out / "plan", dict(fixture=rec))
            value = dict(
                identity=np.r_[ids[1], 0.0, 0.0],
                n=a["n"][1],
                t=a["t"][1],
                label=1,
                usable=True,
            )
            bank = SimpleNamespace(role="D", rows={(10, tuple(keys[1])): value})
            out = p.compact(bank, "B0G_0", p.read_plan()["fixture"])
            eq(out["label"], [-1, 1, -1, -1])
            eq(np.isnan(out["n"][:, 0]), [True, False, True, True])

    def test_paired_folds(self):
        import pandas as pd

        xy = np.array([[-1.0, -1.0], [1.0, -1.0], [0.0, 1.0]])
        raw = np.c_[xy[:, 0], xy[:, 1] ** 2, np.ones(3)]
        t = np.tile(np.eye(3, 2), (3, 1, 1))
        t[:, 1, 1] = 2 * xy[:, 1]
        m = p.h.single(xy, raw, t)
        m["ok"] = np.array([True])
        self.assertLess(p.derivative_check(m, 2), 1.0e-8)
        close(
            p.precise_null(m, 2, 0, np.zeros(2), 1.0e-5), [2, 0], atol=1.0e-12
        )
        pieces = pd.DataFrame(dict(face=[0, 0], hi=[0.0, 1.0]))
        seam = p.joins(m, pieces, 0.25, 2)[0]
        close([seam["angle"], seam["crease"]], [0, 0])
        self.assertFalse(seam["flip"])
        ref = pd.DataFrame(
            dict(
                radius=[1.0, 1.1],
                sign=[1, -1],
                spacing=0.1,
                uncertainty=0.001,
                resolved=True,
            )
        )
        pool = pd.DataFrame(
            dict(
                radius=[1.02, 1.09], left=1, right=-1, isolated=True, seam=False
            )
        )
        close(p.history_match(ref, pool).match.values, [1.02, np.nan])

    def test_reliable_screen(self):
        n = np.tile([0.0, 0.0, 1.0], (2, 1))
        data = dict(
            SkyDirection=n,
            State=np.c_[n, -n],
            SkyJacobian=np.tile(np.eye(3, 2) * [2, -3], (2, 1, 1)),
            PixelJacobian=np.tile(np.diag([0.25, 0.5]), (2, 1, 1)),
            AngularDeterminant=np.full(2, -6.0),
            Time=np.zeros(2),
            identity=np.zeros((2, 4)),
            BeamValid=np.ones(2),
            CentralValid=np.ones(2),
            BeamReason=np.array([0, 3]),
            RayStatus=np.full(2, p.z.v.ESCAPED),
        )
        values = p.metrics(data)
        close(values["J"], [-0.75, np.nan])
        eq(values["reliable"], [True, False])
        (self.out / "lock").write_text("")
        rt = np.array([[1.0, 0.0], [2.0, 0.0]])
        keys = p.z.encode(p.screen(2, rt))
        data["identity"] = np.c_[keys[:, 0], np.arange(2), keys[:, 1:]]
        bank = p.Bank("B")
        bank.add(10, data)
        eq(bank.sample("cached", rt, 10)["reliable"], [True, False])
        s = p.slices(bank, [[1.0, 0.0, 2.0, -1]])
        eq(s.ok.values, [False])
        eq(s.center.values, [1.5])

    def test_anchor_identity(self):
        (self.out / "anchor2.csv").write_text("radius\n2\n5\n")
        (self.out / "anchor0.csv").write_text("radius\n9\n")
        eq(p.constants(), (2, 5, 3, 9))
        path = self.out / "anchor2.csv"
        (self.out / "lock").write_text(p.b.sha(path) + " " + str(path))
        eq(p.digest(), p.b.sha(self.out / "lock"))
        path.write_text("radius\n1\n")
        with self.assertRaises(AssertionError):
            p.digest()
        eq(dict(p.D_cases())["C0D_1536"], "B0D_1536")
        for name in ("Amodel", "Acold"):
            folder = self.out / name
            folder.mkdir()
            (folder / "keys").write_text("3")
            p.seal(folder / "index", dict(keys=p.b.sha(folder / "keys")))
        eq(p.checked("A"), self.out / "Amodel")
        (self.out / "Amodel" / "keys").write_text("4")
        with self.assertRaises(AssertionError):
            p.checked("A")

    def test_derivative_columns(self):
        import pandas as pd

        ref = pd.DataFrame(
            [
                dict(
                    n0=0.0,
                    n1=0.0,
                    n2=1.0,
                    Tx0=2.0,
                    Ty0=0.0,
                    Tx1=0.0,
                    Ty1=0.1,
                    Tx2=0.0,
                    Ty2=0.0,
                    J=0.2,
                    s1=2.0,
                    s2=0.1,
                )
            ]
        )
        result = p.accuracy(ref.assign(Ty1=-0.1, J=-0.2), ref)
        close(
            result[["x", "y", "signedJ", "scaledJ", "angle"]].values,
            [[0, 0.2, -0.4, 0.1, 0]],
        )

    def test_bracket_budget(self):
        rt = np.c_[np.arange(8.0), [0, 0, 0, 0, 1, 1, 1, 1]]
        data = dict(
            J=np.array([1, -1, 1, 0, -1, 1, -1, 1]), reliable=np.ones(8, bool)
        )
        data["reliable"][6] = False
        eq(p.brackets(rt, data), [[0, 0, 1, 1], [1, 0, 2, -1], [4, 1, 5, -1]])
        (self.out / "anchor2.csv").write_text("radius,uncertainty\n4.6,0.1\n")

        def sample(tag, points, tol):
            eq(points, [[4.5, 1.0]])
            return dict(J=[1], reliable=[True])

        bank = SimpleNamespace(role="B", sample=sample, used=0)
        eq(
            p.refine(bank, "mid", rt, data, 1.0e-8, 1, 0.5, 1),
            [[4, 1, 4.5, -1], [0, 0, 1, 1], [1, 0, 2, -1]],
        )
        bank.used = 1
        eq(p.refine(bank, "mid", rt, data, 1.0e-8, 1, 0.5, 1)[0], [4, 1, 5, -1])

    def test_event_ties(self):
        import pandas as pd

        left = pd.DataFrame(dict(radius=[2.0, 2.25, 4.0], left=[1, 1, -1]))
        right = pd.DataFrame(dict(radius=[3.0, 1.0, 4.0], left=[1, 1, 1]))
        pairs = list(p.match_events(left, right, 1.0))
        eq(
            [r.radius if r is not None else None for _, r, _ in pairs],
            [1, 3, None],
        )
        eq([flag for _, _, flag in pairs], [True, True, False])
        close(
            p.weighted(np.array([4, 1, 2]), np.array([1, 2, 1])),
            [np.sqrt(5.5), 1, 4, 4],
        )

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

    def test_common_profiles(self):
        root = self.out
        p.table(root / "anchor0.csv", dict(radius=[1.0]))
        p.table(root / "anchor2.csv", dict(radius=[2.0, 3.0], uncertainty=0.01))
        p.table(root / "Bbrackets.csv", dict(center=[2.005, 3.0], ok=True))
        r = p.profile()[:769, 0]
        ref = p.pd.DataFrame(
            dict(r=r, J=1.0, parity=1, n0=0.0, n1=0.0, n2=1.0, s1=1.0, s2=1.0)
        )
        for name in ("Bcentral", "Btruth"):
            p.table(root / (name + ".csv"), ref)
        q = ref.assign(
            case="M010",
            method="H",
            t=0,
            J=-1.0,
            parity=-1,
            errorangle=0.0,
            errorJ=2.0,
            errorT=1.0,
            errorr=1.0,
            errort=0.0,
            errords2=0.0,
            edge=0.1,
            donor=np.where(r == 2, 0, 0.1),
            face=0,
            reason="native",
            errorscaledJ=2.0,
        )
        p.table(root / "Cprofiles.csv", q)
        p.table(root / "Aprofiles.csv", q.assign(case="B2"))
        p.diagnostics()
        close(p.csv(root / "flanks.csv").offset, [-0.125, 0, 0.125] * 4)
        folder = root / "Cmodel"
        folder.mkdir()
        p.table(folder / "vertices.csv", dict(case=["M010"] * 3))
        p.table(folder / "pieces.csv", dict(case=["M010"], face=0))
        p.table(
            folder / "M010faces.csv",
            dict(reason=["native"], extent=1.0, change=0.1),
        )
        p.table(
            root / "Cpairs.csv",
            [
                dict(
                    case="M010",
                    method="H",
                    strict=0,
                    j=0,
                    pair=False,
                    supported=True,
                )
            ],
        )
        p.table(
            root / "Cevents.csv",
            [dict(case="M010", method="H", left=-1, seam=True, radius=2.0)],
        )
        p.intervals()
        out = p.csv(root / "Cintervals.csv")
        close(out.wrong.values, [1.0, 1 / 768, 1.0, 767 / 768])
        eq(out.seamCandidates.values, 1)
        p.seal(root / "plan", dict(M010=dict(tri=[[0, 1, 2]])))
        p.table(
            root / "Cmoves.csv",
            [
                dict(
                    case="M010",
                    method="H",
                    r=2.0,
                    applicable=True,
                    measured=0.025,
                    proxy=0.01,
                    proxyNorm=0.01,
                )
            ],
        )
        p.departures("C")
        close(p.csv(root / "CfineMoves.csv").measured.item(), 0.02)
        eq(p.csv(root / "Ccells.csv").wrong.values, [769, 769])

    def test_seam_classification(self):
        root = self.out
        p.table(root / "anchor0.csv", dict(radius=[1.0], uncertainty=1.0e-8))
        p.table(root / "anchor2.csv", dict(radius=[2.0, 3.0]))
        branches = []
        for method, side in itertools.product("QH", [-1, 1]):
            branches.append(
                dict(
                    method=method,
                    side=side,
                    case="B0G_0",
                    radius=1.0,
                    t=0.0,
                    valid=True,
                    generic=True,
                    seam=True,
                    follow=True,
                    sameFace=False,
                    vertex=False,
                    relative=0.00075,
                    jump=0.0,
                    width=0.1,
                    M0=1.0,
                    M1=0.0,
                    M2=0.0,
                    M3=0.0,
                    M4=0.0,
                    M5=0.0,
                )
            )
        folder = root / "Dmodel"
        folder.mkdir()
        p.table(folder / "branches.csv", branches)
        (root / "Dcold").mkdir()
        for name in ("Dmodel", "Dcold"):
            p.seal(
                root / name / "index",
                {"branches.csv": p.b.sha(folder / "branches.csv")},
            )
        (root / "score/B0G_0").mkdir(parents=True)
        p.table(
            root / "score/B0G_0/cuts.csv",
            dict(method=["Q", "H"], strict=[True, False], native=True),
        )
        rt = np.array([[1.0 - 1.0e-8, 0.0], [1.0 + 1.0e-8, 0.0]])
        for name in ("brackets", "coarse"):
            p.seal(root / name, [[rt[0, 0], 0.0, rt[1, 0], -1]])
        bank = SimpleNamespace(root=root, role="E", reg=0, rows={})
        for tol in (8, 10):
            for key, sign in zip(p.z.encode(p.screen(0, rt)), [-1, 1]):
                bank.rows[tol, tuple(key)] = dict(
                    n=np.array([0.0, 0.0, 1.0]),
                    t=np.diag([1.0, sign, 0.0])[:, :2],
                    usable=True,
                    label=1,
                    time=0.0,
                    angular=1.0,
                    status=0,
                )
        with (
            patch.object(p, "U", root),
            patch.object(p, "campaign", return_value=bank),
            patch.object(p, "mirrored", return_value=rt),
            patch.object(p, "D_cases", return_value=[("B0G_0", "B0G_0")]),
        ):
            p.auditD()
        result = p.csv(root / "Dscore.csv")
        eq(result.primary.tolist(), ["interior", "compatible"])
        eq(result.half.tolist(), ["interior", "derivative"])

    def test_regular_orientation(self):
        p.table(self.out / "anchor0.csv", dict(radius=[1.0]))
        p.table(self.out / "anchor2.csv", dict(radius=[2.0, 3.0]))
        rt = np.array([[2.0, 0.0], [2.0, 1.0], [3.0, 0.0]])
        keys = p.z.encode(p.screen(2, rt))
        p.seal(
            self.out / "plan", dict(M010=dict(key=keys, rt=rt, tri=[[0, 1, 2]]))
        )
        bank = SimpleNamespace(
            role="C",
            rows={(10, tuple(k)): dict(n=[0.0, 0.0, 1.0]) for k in keys},
        )
        with self.assertRaises(AssertionError):
            p.C_models(self.out, bank)

    def test_key_order(self):
        with patch.object(p, "constants", return_value=(2.0, 4.0, 2.0, 1.0)):
            name, rt, tri = next(p.grid())
        eq(name, "M000")
        eq(rt[[0, -1]], [[-1.0, -4.0], [7.0, 4.0]])
        eq(tri.shape, (32, 3))
        n = np.array([[0.0, 0.0, 1.0]])
        t = np.array([[[2.0, 0.0], [0.0, -3.0], [0.0, 0.0]]])
        close(
            p.vectors(n, t)[["J", "parity", "s1", "s2"]].values,
            [[-6, -1, 3, 2]],
        )
        eq(p.unique([[2, 1], [1, 2], [2, 1]]), [(2, 1), (1, 2)])

    def test_partition_profiles(self):
        import matplotlib.pyplot as plt

        with (
            patch.object(p.sys, "argv", ["study", "models", "C"]),
            patch.object(p, "models") as models,
        ):
            p.main()
            eq([c.args for c in models.call_args_list], [("C",), ("C", True)])
        (self.out / "Cmodel").mkdir()
        for name in (
            "Bcentral",
            "Cmodel/vertices",
            "Cmodel/pieces",
            "Cprofiles",
            "Cevents",
        ):
            p.table(
                self.out / (name + ".csv"),
                dict(
                    case=["z", "a", "z"],
                    lo=[-0.1, -0.2, -0.3],
                    hi=0.0,
                    t=[0.0, 0.0, 1.0],
                ),
            )
        with (
            plt.rc_context(),
            patch.object(p, "constants", return_value=(2.0, 4.0, 2.0, 3.0)),
            patch.object(p, "profile_plot") as draw,
        ):
            p.plot_profiles("C", 1, 2)
        self.assertEqual(draw.call_count, 1)
        _, name, data, _, events, pieces, donors = draw.call_args.args
        self.assertEqual(name, "z")
        eq(data.index.values, [0])
        eq(events.index.values, [0, 2])
        eq(donors.index.values, [0, 2])
        close(pieces.lo, [2.9, 2.7])
        close(pieces.hi, 3.0)


if __name__ == "__main__":
    unittest.main()
