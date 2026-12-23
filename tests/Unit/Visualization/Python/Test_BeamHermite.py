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

    def test_plot_uncertainty(self):
        import matplotlib.pyplot as plt
        from matplotlib.axes import Axes

        root = Path(self.stack.enter_context(TemporaryDirectory()))
        for folder in ("score", "predict", "ingest", "model"):
            (root / folder).mkdir()
        for folder, name in [
            ("score", "samples"),
            ("score", "events"),
            ("predict", "pieces"),
            ("predict", "switches"),
        ]:
            h.write(
                root / folder,
                name,
                [
                    dict(i=i, k=k, arm=arm, method="H")
                    for i, k, arm in [
                        (2, 3, "E66"),
                        (1, 3, "E66"),
                        (2, 4, "E66"),
                        (2, 3, "B"),
                    ]
                ],
            )
        for name in ("ingest", "model"):
            h.save(root / name, "2E66", dict(xy=self.x))
        h.write(
            root,
            "reference2",
            [dict(k=3, resolved=False, distance=0.2, uncertainty=0.025)],
        )
        h.write(root, "scan2", [dict(k=3)])
        h.write(root, "capture2_1e-10_2000", dict(radius=np.ones(8)))
        with (
            patch.object(h, "ROOT", root),
            patch.object(
                h.pd.DataFrame,
                "query",
                autospec=True,
                side_effect=h.pd.DataFrame.query,
            ) as query,
            patch.object(h.z, "BC", root),
            patch.object(
                Axes, "axvspan", autospec=True, side_effect=OSError("span")
            ) as span,
        ):
            with self.assertRaisesRegex(OSError, "span"):
                h.figures(root)
            ax, a, b = span.call_args.args
            plt.close(ax.figure)
            close([a, b], [0, 0.225])
            eq(query.call_args.args[0].index.values, [0])

    def test_foreign_archive(self):
        root = Path(self.stack.enter_context(TemporaryDirectory()))
        self.stack.enter_context(patch.multiple(h.z, ROOT=root, BC=root))
        (root / "lock").write_text("")
        (root / "controls.exit").write_text("0")
        (root / "T0_6_500_x_0.reserved").write_text("old")
        h.z.b.seal(root / "T0_6_500_x_0.json", dict(protocol="stale"))
        with self.assertRaises(AssertionError):
            h.baseline(root)
        (root / "bank").mkdir()
        h.z.b.seal(root / "bank/lock.json", dict(files={"60_16.npz": "old"}))
        h.z.b.seal(
            root / "sample.json", dict(strata=[dict(Nh=2, nh=2, chosen=[0, 1])])
        )
        for name in ("60_16", "60_16_E66"):
            h.save(root / "bank", name, dict(ref=np.ones(2)))
        g = dict(
            ids=np.array([0, 2]), pop=np.array([0, 2]), weight=np.ones((2, 8))
        )
        with (
            patch.object(h.e, "ROOT", root),
            patch.object(h.z.b, "ROOT", root),
            patch.object(h.e.a, "load_geometry", return_value=g),
            self.assertRaises(AssertionError),
        ):
            h.photo(root)

    def test_summary_counts(self):
        root = Path(self.stack.enter_context(TemporaryDirectory()))
        for folder in ("score", "predict", "event_check"):
            (root / folder).mkdir()
        base = dict(arm="E66", method="H", i=0, k=1)
        counts = dict.fromkeys(
            "total sky native match strict onSupport miss gain loss extra"
            " smoothExtra falseSky ambiguous jumps creases".split(),
            0,
        )
        h.write(root / "score", "cuts", [dict(counts, **base, total=3)])
        h.write(
            root / "score",
            "crossings",
            [
                dict(
                    base,
                    multiplicity=2,
                    face=4,
                    reason="pair",
                    seam=False,
                    radius=r,
                    sign=s,
                    match=r,
                    strict=r,
                )
                for r, s in [(1, 1), (1.02, -1)]
            ],
        )
        for folder, name in [
            ("score", "samples"),
            ("score", "events"),
            ("event_check", "limits"),
        ]:
            h.write(root / folder, name, [base])
        h.write(
            root / "predict",
            "switches",
            [dict(base, kind="jump", jump=u) for u in [1.0, 3.0]],
        )
        with (
            patch.object(h, "ROOT", root),
            patch.object(h.z, "SPINS", []),
            patch.object(
                h.z,
                "table",
                return_value=h.pd.DataFrame(
                    [dict(base, method="D3", kind="jump", jump=0.0)]
                ),
            ),
        ):
            h.summary(root)
            eq(h.csv(root / "repeated.csv").expected.item(), "+-")
            close(
                h.csv(root / "jumps.csv").query("method=='H'").p95.item(), 2.9
            )
            with self.assertRaises(AssertionError):
                h.recount(root)

    def test_oriented_ingest(self):
        from types import SimpleNamespace

        root = Path(self.stack.enter_context(TemporaryDirectory()))
        rows = dict(
            RayIndex=np.array([1, 0, 128]),
            SampleId=np.zeros(3, int),
            PixelOffset=np.zeros((3, 2)),
            BeamValid=np.ones(3),
            SkyDirection=np.tile([0.0, 0.0, 1.0], (3, 1)),
            SkyJacobian=np.tile(np.eye(3, 2), (3, 1, 1)),
            PixelJacobian=np.tile([[2.0, 3.0], [1.0, 2.0]], (3, 1, 1)),
        )
        index = SimpleNamespace(
            rows=rows,
            classes=np.zeros(3, int),
            footprints=dict(
                SkyMap=rows["PixelJacobian"],
                Basis=np.tile(np.eye(2, 3), (3, 1, 1)),
            ),
        )
        scene = SimpleNamespace(
            search=SimpleNamespace(
                fs=[SimpleNamespace(index=index)] * len(h.e.x.NAMES)
            ),
            mesh=dict(E66=h.z.w.Mesh([[0, 0], [6, 0], [0, 6]], [1, 1, 1])),
        )
        with (
            patch.object(h.z, "fields", return_value=[]),
            patch.object(h.z.w, "frozen", return_value=scene),
            patch.object(
                h.e,
                "energies",
                return_value={(i, 0.0, 0.0): 1 for i in [0, 1, 128]},
            ),
        ):
            h.ingest(root)
            data = h.load(root / "3E66.npz")
            eq(data["ids"][:, 0], [0, 128, 1])
            eq(data["t"][0], [[2.0, 3.0], [1.0, 2.0], [0.0, 0.0]])
            rows["PixelJacobian"][0, 0, 0] = -2
            with self.assertRaises(AssertionError):
                h.ingest(root)

    def test_native_and_fallback(self):
        import pandas as pd

        root = Path(self.stack.enter_context(TemporaryDirectory()))
        self.stack.enter_context(patch.object(h, "ROOT", root))
        for name in ("ingest", "model", "predict"):
            (root / name).mkdir()
        xy = h.z.CENTER + self.x
        n = np.tile([0.0, 0.0, 1.0], (3, 1))
        t = np.tile(np.eye(3, 2), (3, 1, 1))
        h.save(root / "ingest", "0B", dict(xy=xy, n=n, t=t))
        model = h.single(xy, np.c_[self.x, np.ones(3)], t)
        h.save(root / "model", "0B", dict(model, ok=np.array([True])))
        for k in range(8):
            seg = pd.DataFrame(
                dict(
                    lo=[0.0, 0.1],
                    hi=[0.1, 0.2],
                    face=[0, -1],
                    visible=1,
                    site=0,
                    ok=True,
                    base=1,
                )
            )
            h.write(root / "ingest", f"0B{k}", seg)
            (root / "ingest" / f"0B{k}.json").write_text("[]")
        h.predict(root / "predict")
        pieces = h.csv(root / "predict/pieces.csv")
        eq(pieces.native.values, [True, False] * 8)
        seams = h.csv(root / "predict/switches.csv")
        eq(seams.kind.tolist(), ["jump"] * 24)
        self.assertTrue((seams.jump > 0.1).all())
        from types import SimpleNamespace

        h.write(root / "predict", "events", [dict(i=0, arm="B", k=0)])
        h.save(
            root / "ingest",
            "0B",
            dict(ids=np.array([[0, 0]]), offset=np.zeros((1, 2))),
        )
        field = SimpleNamespace(z=np.ones((1, 2)), grid=np.array([0]))
        with (
            patch.object(h.z, "fields", return_value=[("B", field)]),
            self.assertRaises(AssertionError),
        ):
            h.event_check(root)

    def test_model_archive(self):
        import json

        with TemporaryDirectory() as tmp, patch.object(h, "ROOT", Path(tmp)):
            root = Path(tmp)
            (root / "ingest").mkdir()
            (root / "lock").write_text("")
            n, t = h.analytic("flat", self.x * 0.1)
            close(h.unit(np.array([0.0, 3.0, 4.0])), [0, 0.6, 0.8])
            h.save(
                root / "ingest",
                "0B",
                dict(
                    xy=self.x,
                    tri=np.array([[0, 1, 2]]),
                    label=np.ones(3),
                    n=n,
                    t=t * 0.1,
                    usable=np.ones(3, bool),
                    ids=np.zeros((3, 2)),
                    offset=np.zeros((3, 2)),
                ),
            )
            (root / "ingest/seal").write_text(
                json.dumps(dict(files=h.digest(root / "ingest")))
            )
            with patch.object(h.sys, "argv", ["study", "model"]):
                h.runner()
            m = h.load(root / "model/0B.npz")
            eq(m["ok"], [True])
            close(m["H"][0, :3], n)
            h.stage("model", h.model, resume=True)
            (root / "model/0B.csv").write_text("stale")
            with self.assertRaises(AssertionError):
                h.stage("model", h.model, resume=True)

    def test_hidden_crossings(self):
        with TemporaryDirectory() as tmp, patch.object(h, "ROOT", Path(tmp)):
            root = Path(tmp)
            h.synthetic(root)
            bump = h.csv(root / "bump.csv")
            idx = np.flatnonzero(np.diff(np.sign(bump.D)))
            eq(len(idx), 2)
            self.assertTrue((bump.y.iloc[idx] > 0).all())
            self.assertGreater(bump.D.iloc[0] * bump.D.iloc[-1], 0)
            close(
                h.csv(root / "inverse.csv")["2"],
                [-0.2, 0.2, -0.1, 0.1, -0.05, 0.05],
            )
            for i, name in enumerate(("ingest", "model")):
                (root / name).mkdir()
                h.save(root / name, "0U", dict(tag=[2 + i]))
            eq([a["tag"][0] for a in h.models(0, "U")], [2, 3])

    def test_projected_derivative(self):
        t = np.tile(np.eye(3, 2), (3, 1, 1))
        m = h.single(self.x, np.c_[self.x, np.ones(3)], t)
        close(h.independent(m, 1, 0, [0.0, 0.0]), 1)
        p = np.array([0.2, -0.1])
        raw = np.r_[p, 1.0]
        n = raw / np.linalg.norm(raw)
        expected = (np.eye(3) - np.outer(n, n))[:, :2] / np.linalg.norm(raw)
        value, j, d = h.evaluate(m, 1, 0, p)
        close(value, n)
        close(j, expected)
        close(d, np.linalg.norm(raw) ** -3)
        for step in (1.0e-4, 1.0e-5):
            for i, v in enumerate(step * np.eye(2)):
                delta = (
                    h.evaluate(m, 1, 0, p + v)[0]
                    - h.evaluate(m, 1, 0, p - v)[0]
                )
                close(delta / (2 * step), expected[:, i], atol=1.0e-8)
        t[:, 1, 1] = 2 * self.x[:, 1]
        m = h.single(
            self.x, np.c_[self.x[:, 0], self.x[:, 1] ** 2, np.ones(3)], t
        )
        fold = h.fold(m, 2, 0, np.zeros(2), 1.0e-5)
        self.assertTrue(fold["generic"])
        close(fold["nullDerivative"], 2)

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

    def test_cut_ledger(self):
        root = Path(self.stack.enter_context(TemporaryDirectory()))
        self.stack.enter_context(patch.object(h, "ROOT", root))
        self.stack.enter_context(patch.object(h.z, "BC", root))
        for name in ("ingest", "model", "predict"):
            (root / name).mkdir()
        # Each historical arm sees the same pair of opposite signs.
        xy = h.z.CENTER + np.array(
            [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]]
        )
        mesh = h.z.w.Mesh((6 * xy).astype(int), np.ones(4, int))
        base = []
        for i in range(3):
            for arm in ("B", "E66"):
                h.save(
                    root / "ingest",
                    f"{i}{arm}",
                    dict(xy=xy, tri=mesh.tri, label=mesh.label),
                )
                h.save(
                    root / "model",
                    f"{i}{arm}",
                    dict(
                        x=xy[mesh.tri],
                        ok=np.zeros(2, bool),
                        why=np.array(["control", "control"]),
                    ),
                )
                for k in range(8):
                    base.append(
                        dict(
                            i=i,
                            k=k,
                            arm=arm,
                            method="D3",
                            radius=0.15,
                            face=mesh.find(h.z.radial(k, [0.15]))[0],
                            visible=1,
                            ok=True,
                            uniform=False,
                            x=0.0,
                            y=0.0,
                            z=1.0,
                            det=1.0,
                            small=1.0,
                        )
                    )
            h.write(
                root,
                f"capture{i}_1e-10_2000",
                dict(radius=np.zeros(8), lo=np.zeros(8)),
            )
            h.write(
                root,
                f"scan{i}",
                dict(
                    k=np.arange(8),
                    radius=0.15,
                    visibility=1,
                    x=0.0,
                    y=0.0,
                    z=1.0,
                ),
            )
            h.write(
                root,
                f"reference{i}",
                [
                    dict(
                        k=k, resolved=True, radius=r, sign=s, uncertainty=1.0e-9
                    )
                    for k in range(8)
                    for r, s in [(0.2, 1), (0.4, -1)]
                ],
            )
        h.write(root, "points", base)
        h.write(
            root,
            "matched",
            [
                dict(
                    row,
                    radius=r,
                    match=np.nan,
                    prediction=1,
                    uncertainty=1.0e-9,
                )
                for row in base
                for r in [0.2, 0.4]
            ],
        )
        rings = [
            dict(
                row,
                radius=0.8,
                left=-1,
                right=1,
                seam=False,
                isolated=True,
                generic=True,
                kind="crease",
                jump=0.0,
            )
            for row in base
        ]
        for name in ("switches", "extraRings"):
            h.write(root, name, rings)
        for name in ("pieces", "events", "switches"):
            h.write(
                root / "predict", name, [dict(row, method="H") for row in rings]
            )
        # The final historical guard requires 106 roots per arm.
        with self.assertRaises(AssertionError):
            h.score(root)
        cuts = h.csv(root / "cuts.csv")
        eq(cuts.reference.tolist(), ["+-"] * 192)
        eq(cuts.query("method=='H'").smoothExtra.values, np.ones(48))
        eq(cuts.native.values, 0)

    def test_bernstein_inverse(self):
        # The quadratic x**2 has only its last coefficient in either basis.
        for matrix in h.interpolation(2):
            close(matrix @ [0.0, 0.25, 1.0], [0.0, 0.0, 1.0], atol=1.0e-15)


if __name__ == "__main__":
    unittest.main()
