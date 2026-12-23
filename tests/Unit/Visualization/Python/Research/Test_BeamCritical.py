# Distributed under the MIT License.
# See LICENSE.txt for details.
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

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

    def test_capture_plot(self):
        import matplotlib.pyplot as plt
        from matplotlib.axes import Axes

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(z, "BC", Path(tmp)),
        ):
            for name in ("points", "switches", "extraRings", "reference0"):
                z.csv(z.BC / (name + ".csv"), z.pd.DataFrame([dict(k=4)]))
            z.csv(
                z.BC / "capture0_1e-10_2000.csv",
                z.pd.DataFrame(dict(radius=np.arange(5.0))),
            )
            z.csv(
                z.BC / "scan0.csv",
                z.pd.DataFrame(
                    dict(k=[0, 4], radius=[1.0, 4.25], D=[2.0, -3.0])
                ),
            )
            with patch.object(
                Axes, "scatter", autospec=True, side_effect=OSError("plot")
            ) as plot:
                with self.assertRaisesRegex(OSError, "plot"):
                    z.figures()
                ax, x, y = plot.call_args.args
                plt.close(ax.figure)
                eq(x.values, [0.25])
                eq(y.values, [-3.0])

    def test_donor_protocol(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        (root / "controls.exit").write_text("0")
        (root / "lock").write_text("")
        previous = z.d.ROOT
        with (
            patch.multiple(z, ROOT=root, DONOR=root, BC=root),
            patch.object(z.d, "stage") as stage,
        ):
            z.donor("scene", True)
            stage.assert_called_once_with("scene", True)
            self.assertEqual(
                z.b.read(root / "controls.json")["protocol"],
                z.b.sha(root / "lock"),
            )
        self.assertEqual(z.d.ROOT, previous)
        with patch.multiple(z, ROOT=root, BC=root):
            (root / "T0_6_500_x_0.reserved").write_text("old")
            z.b.seal(root / "T0_6_500_x_0.json", dict(protocol="stale"))
            with self.assertRaises(AssertionError):
                z.audit()

    def test_observer_orientation(self):
        # Orthogonalize the Cartesian directions in the observer rest frame.
        spin = 0.999
        a = 60
        pos = np.array([np.hypot(50.0, spin) * np.sqrt(3) / 2, 0.0, 25.0])
        l = np.array(
            [
                1.0,
                50 * pos[0] / (2500 + spin**2),
                -spin * pos[0] / (2500 + spin**2),
                0.5,
            ]
        )
        g = np.diag([-1.0, 1.0, 1.0, 1.0]) + 2 * 50 / (
            2500 + 0.25 * spin**2
        ) * np.outer(l, l)
        meta = dict(NumRays=12288, OnlyUpperHalf=0)
        for k, x in zip("XYZ", pos):
            meta["CameraPosition" + k] = x
        basis = []
        for name, v in zip(
            ("FourVelocity", "Forward", "Up", "Right"),
            (np.eye(4)[0], np.r_[0.0, -pos], np.eye(4)[3], np.eye(4)[2]),
        ):
            for u in basis:
                v = v - u * (v @ g @ u) / (u @ g @ u)
            v = v / np.sqrt(abs(v @ g @ v))
            basis.append(v)
            for k, x in zip("TXYZ", v):
                meta["Camera" + name + k] = x
        close(z.orientation(meta, a), basis)
        from unittest.mock import Mock

        ref = Mock(options={}, stencil={})
        meta.update(AbsTol=1.0e-9, RelTol=1.0e-9, IntegrationTime=500)
        ref.metadata.return_value = meta
        self.stack.enter_context(
            patch.object(z.v, "ReferenceRayTracer", return_value=ref)
        )
        self.stack.enter_context(
            patch.object(z.f, "AnalyticBeamTracer", return_value="beam")
        )
        bg = self.stack.enter_context(patch.object(z.rt, "KerrSchild"))
        self.stack.enter_context(
            patch.object(
                z.b,
                "scene",
                return_value=dict(metadata={}, cacheKey="Background=old"),
            )
        )

        with patch.object(z.b, "key", return_value="fine"):
            eq(z.binding(spin, 1.0e-9, 500), ("fine", "beam", ref))
        bg.assert_called_once_with(mass=1.0, spin=[0.0, 0.0, spin])
        for k in "TXYZ":
            meta["CameraRight" + k] *= -1
        with self.assertRaises(AssertionError):
            z.orientation(meta, a)

    def test_verified_crossing(self):
        from unittest.mock import Mock

        # The projected determinant of (x,y) -> (x^2,y,1)/norm
        # changes sign at x=0. The capture disk has radius 0.5.
        def trace(tag, points):
            x, y = (points - z.CENTER - [1.34, 0]).T
            raw = np.c_[x * x, y, np.ones(len(x))]
            r = np.linalg.norm(raw, axis=1)
            n = raw / r[:, None]
            t = np.tile(np.eye(3, 2), (len(x), 1, 1))
            t[:, 0, 0] = 2 * x
            t = (t - n[:, :, None] * (n[:, None, :] @ t)) / r[:, None, None]
            return dict(
                SkyDirection=n,
                State=np.c_[n, -n],
                SkyJacobian=t,
                PixelJacobian=np.tile(np.eye(2), (len(x), 1, 1)),
                visibility=(
                    np.linalg.norm(points - z.CENTER, axis=1) > 0.5
                ).astype(int),
                AngularDeterminant=2 * x / r**3,
                Time=x * 0,
                BeamValid=x * 0 + 1,
                BeamReason=x * 0,
                RayStatus=x * 0,
            )

        bank = Mock(side_effect=trace, calls=0, prefix="synthetic")
        grid = z.pd.DataFrame(dict(radius=[1.0, 1.2, 1.5, 1.6], k=0, level=16))
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.multiple(z, BC=Path(tmp), SPINS=z.SPINS[:1]),
            patch.object(z, "Bank", return_value=bank),
        ):
            z.survey(False)
            close(z.table("capture0").radius.values, 0.5, atol=5.0e-8)
            z.bracket(z.SPINS[0], 1.0e-10, 2000, False, False)
            with patch.object(z, "layout", return_value=grid):
                z.scan(False)
            z.refine(False)
            z.verify(False)
            result = z.table("reference0")
            close(result.radius.values, [1.34], atol=3.0e-6)
            eq(result.resolved.values, [True])
            eq(result.sign.values, [-1])
            for suffix in ("1e-06_2000", "1e-08_500", "1e-08_2000"):
                z.csv(
                    z.BC / ("capture0_" + suffix + ".csv"), z.table("capture0")
                )
            z.diagnostics()
            eq(z.table("cuts").roots.values, [1])
            close(z.table("cuts").gap.values, [0.3])

    def test_incomplete_resume(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.multiple(z, BC=root, ROOT=root))
        (root / "lock").write_text("")
        (root / "controls.exit").write_text("0")
        z.b.seal(
            root / "R0_1e-06_500_survey_000.json",
            dict(
                key="test",
                kind="R",
                version=1,
                protocol=z.lock(),
                launch=[[0, 2000000, 0.0, 0.0]],
            ),
        )
        with patch.object(z, "encode", return_value=np.zeros((1, 3))):
            with self.assertRaisesRegex(
                ValueError, "Resume attempted new work"
            ):
                z.resume_all()

    def test_flank_limit(self):
        from types import SimpleNamespace

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(z, "BC", Path(tmp)),
        ):
            root = Path(tmp)
            z.csv(
                root / "roots0.csv",
                z.pd.DataFrame(dict(k=0, radius=[1.0, 1.002, 2.0])),
            )
            z.csv(
                root / "capture0_1e-10_2000.csv",
                z.pd.DataFrame(dict(radius=[0.5])),
            )
            z.csv(
                root / "history0.csv",
                z.pd.DataFrame(
                    dict(
                        k=0,
                        radius=[1.0, 2.0],
                        J00=[1.0, 1200.0],
                        J01=0.0,
                        J10=0.0,
                        J11=1.0,
                        J20=0.0,
                        J21=0.0,
                    )
                ),
            )
            close(z.candidates(0).delta.values, [0.00016, 0.00016, 0.0001])

    def test_regenerate_pieces(self):
        from types import SimpleNamespace

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(z, "BC", Path(tmp)),
        ):
            points = np.array(
                [[63.0, 47.0], [63.0, 48.0], [64.0, 47.0], [64.0, 48.0]]
            )
            mesh = z.w.Mesh(points.astype(int) * 6, np.ones(4, int))
            rows = dict(
                RayIndex=(points[:, 0] + 128 * points[:, 1]).astype(int),
                SampleId=np.zeros(4, int),
                PixelOffset=np.zeros((4, 2)),
                SkyDirection=np.tile([0.0, 0.0, 1.0], (4, 1)),
                BeamValid=np.ones(4),
            )
            index = SimpleNamespace(
                rows=rows,
                classes=np.zeros(4, int),
                mask_code=np.zeros(128 * 96),
                footprints=dict(
                    Basis=np.tile(np.eye(2, 3), (4, 1, 1)),
                    SkyMap=np.tile(np.eye(2), (4, 1, 1)),
                ),
            )
            scene = SimpleNamespace(
                mesh={"B": mesh},
                search=SimpleNamespace(fs=[SimpleNamespace(index=index)]),
            )
            field = z.e.Field(
                scene, "B", {(p, 0.0, 0.0): 1 for p in rows["RayIndex"]}
            )
            field.mat = index.footprints["SkyMap"]
            field.basis = index.footprints["Basis"]
            with patch.object(z, "fields", return_value=[("B", field)]):
                z.reconstruct()
                z.lateral_tests()
                with patch.object(
                    z,
                    "layout",
                    return_value=z.pd.DataFrame(
                        dict(radius=[0.1, 0.25, 0.4], k=0)
                    ),
                ):
                    z.segmentation()
                    eq(z.table("segmentation").mismatch.values, np.zeros(9))

                self.assertTrue(z.table("lateral").query("k==0").seam.all())
                # A prescribed visibility transition and two unmatched roots.
                sw = z.table("switches")
                transition = (
                    sw.query("k==0")
                    .groupby(["i", "arm", "method"])
                    .head(1)
                    .assign(kind="visibility", radius=0.15)
                )
                (z.BC / "switches.csv").unlink()
                z.csv(z.BC / "switches.csv", z.pd.concat([sw, transition]))
                for i in range(3):
                    z.csv(
                        z.BC / f"scan{i}.csv",
                        z.pd.DataFrame(
                            dict(
                                radius=[0.1, 0.4],
                                k=0,
                                x=0.0,
                                y=0.0,
                                z=1.0,
                                visibility=1,
                                screen=1.0,
                            )
                        ),
                    )
                    z.csv(
                        z.BC / f"reference{i}.csv",
                        z.pd.DataFrame(
                            dict(
                                radius=[0.2, 0.3],
                                k=0,
                                resolved=True,
                                uncertainty=1.0e-9,
                                distance=[0.1, 0.2],
                                sign=[-1, 1],
                            )
                        ),
                    )
                    z.csv(
                        z.BC / f"capture{i}_1e-10_2000.csv",
                        z.pd.DataFrame([dict(lo=0.1, radius=0.1)]),
                    )
                z.compare()
                summary = z.table("summary")
                eq(summary.leftSigns.tolist(), ["-+"] * 9)
                close(summary["shift"], 0.05)
                eq(summary.miss.values, 2)
            rings = z.table("rings")
            eq(rings.groupby(["i", "method"]).k.nunique().values, [8] * 9)
            close(
                rings.query("k==0").radius.min(), 0.5 + np.sqrt(np.pi**2 - 0.25)
            )

    def test_piece_boundaries(self):
        from types import SimpleNamespace

        points = np.array(
            [[63.0, 47.0], [63.0, 48.0], [64.0, 47.0], [64.0, 48.0]]
        )
        mesh = z.w.Mesh(points.astype(int) * 6, np.ones(4, int))
        rows = dict(
            RayIndex=(points[:, 0] + 128 * points[:, 1]).astype(int),
            SampleId=np.zeros(4, int),
            PixelOffset=np.zeros((4, 2)),
            SkyDirection=np.tile([0.0, 0.0, 1.0], (4, 1)),
            BeamValid=np.ones(4),
        )
        index = SimpleNamespace(
            rows=rows,
            classes=np.zeros(4, int),
            mask_code=np.zeros(128 * 96),
            footprints=dict(
                Basis=np.tile(np.eye(2, 3), (4, 1, 1)),
                SkyMap=np.tile(np.eye(2), (4, 1, 1)),
            ),
        )
        scene = SimpleNamespace(
            mesh={"B": mesh, "E66": mesh},
            search=SimpleNamespace(
                fs=[SimpleNamespace(index=index)] * len(z.d.x.NAMES)
            ),
        )
        with patch.object(z.w, "frozen", return_value=scene):
            fields = dict(z.fields(0))
        field = fields["B"]
        cuts = z.breaks(field, 0)
        self.assertIn(0.5, cuts)
        results = list(z.pieces(field, 0, cuts[cuts <= 4]))
        for name, pieces, seams, roots in results:
            eq(pieces.owner.values, [3, 2])
            eq([s["kind"] for s in seams], ["jump"])
            close(roots[0]["radius"], 0.5 + np.sqrt(np.pi**2 - 0.25))
            eq([roots[0]["left"], roots[0]["right"]], [1, -1])
            direction, det = z.point_audit(field, 0, np.array([0.5]), pieces)
            close(det, [np.sinc(0.5 / np.pi)])
            limits = z.transverse(field, 0, np.array([0.25]), name)
            eq(limits.seam.values, [True])
            eq(limits[["minus", "plus"]].values, [[2, 3]])
        q = z.pd.DataFrame(
            dict(i=0, k=[0, 1, 0], radius=[3, 1, 2], arm="B", method="D3")
        )
        eq(z.subset(q, 0, 0, "B", "D3").radius.values, [2, 3])

    def test_bank_recovery(self):
        from Test_BeamValidation import FakeReferenceTracer

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.multiple(z, ROOT=root, BC=root))
        (root / "lock").write_text("")
        (root / "controls.exit").write_text("0")
        tracer = FakeReferenceTracer()
        self.stack.enter_context(
            patch.object(z, "binding", return_value=("test", None, tracer))
        )
        bank = z.Bank(z.SPINS[0])
        xy = np.array([[2.0, 0.0], [1.0, 0.25], [2.0, -0.0]])
        a = bank("data", xy)
        eq(a["identity"][:, 1], [2000001, 2000000, 2000001])
        eq(bank.calls, 2)
        restored = z.Bank(z.SPINS[0], resume=True)
        z.append_cache(restored, "data")
        eq(restored("reuse", xy[::-1])["identity"], a["identity"][::-1])
        eq(tracer.num_rays, 2)
        with self.assertRaisesRegex(ValueError, "duplicate key"):
            z.append_cache(restored, "data")

    def test_one_sided_limits(self):
        from types import SimpleNamespace

        a = np.array([[2.0, 0.0], [0.0, 0.25]])

        def bank(tag, points):
            x = points[:, 0] - 63.5
            n = np.tile([0.0, 0.0, 1.0], (len(x), 1))
            t = np.tile(np.eye(3, 2), (len(x), 1, 1))
            t[:, 1, 1] = x - 1.25
            return dict(
                SkyDirection=n,
                State=np.c_[n, -n],
                BeamValid=x * 0 + 1,
                visibility=x < 3,
                SkyJacobian=t,
                PixelJacobian=np.tile(a, (len(x), 1, 1)),
                AngularDeterminant=x - 1.25,
                Time=x,
                RayStatus=x * 0,
                BeamReason=x * 0,
            )

        frame = z.pd.DataFrame(
            dict(k=0, lo=[0.0, 2.0], hi=[2.0, 4.0], sign=[-1, 1])
        )
        roots, steps = z.bisect(bank, frame, "cut", 2)
        eq(roots.valid.values, [True, False])
        eq(roots.radius.values, [1.25, 3.0])
        close(steps.screen.values, [-0.125, np.nan, 0.125])
        f = SimpleNamespace(
            mat=np.array([np.eye(2)]),
            z=z.CENTER[None, :],
            basis=np.eye(2, 3)[None, :],
            rows=dict(SkyDirection=np.array([[0.0, 0.0, 1.0]])),
        )
        eq(list(z.rings(f, 0, 0, 0, 2 * np.pi)), [(np.pi, 1)])
        f.z = np.zeros((1, 2))
        n, j, d = z.mapped(f, np.array([0]), np.array([[np.pi / 2, 0.0]]))
        close(n, [[1, 0, 0]], atol=1.0e-15)
        close(d, [2 / np.pi])

    def test_sealed_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.stack.enter_context(patch.object(z, "BC", root))
            self.stack.enter_context(patch.object(z, "ROOT", root))
            (root / "controls.exit").write_text("0")
            (root / "lock").write_text(
                z.b.sha(root / "controls.exit")
                + " "
                + str(root / "controls.exit")
            )
            eq(z.lock(), z.b.sha(root / "lock"))
            gate = root / "gate"
            z.gate(gate, dict(index=3))
            eq(z.gate(gate, dict(index=3))["index"], 3)
            with self.assertRaises(AssertionError):
                z.gate(gate, dict(index=4))
            z.write(root / "data", index=[5, 3])
            with np.load(root / "data") as saved:
                eq(saved["index"], [5, 3])
            self.assertFalse((root / "data.partial").exists())
            (root / "T1.reserved").write_text("[17, 0]")
            eq(z.budget("T", 74983, True), 17)
            with self.assertRaises(ValueError):
                z.budget("T", 74984, True)
            df = z.pd.DataFrame(
                dict(k=[0], valid=True, width=0.01, radius=3.0, right=1)
            )
            z.csv(root / "capture0_1e-10_2000.csv", df)
            layout = z.layout(z.SPINS[0])
            eq(layout.query("k==0 and radius==3.1").level.to_numpy(), [16])
            z.csv(root / "scan0.csv", df)
            close(z.coords(z.read_grid(0)), [[66.5, 47.5]])
            eq(z.table("scan0").right.to_numpy(), [1])

    def test_root_support(self):
        g = z.pd.DataFrame(
            dict(
                k=0,
                radius=np.arange(6.0),
                screen=[1, 0, 1, np.nan, -1, 1],
                s2=[2, 1, 2, 3, 4, 5],
                x=0.0,
                y=0.0,
                z=1.0,
            )
        )
        eq(z.brackets(g).values, [[0, 0, 1, 1], [0, 1, 2, 0], [0, 4, 5, -1]])
        eq(z.suspicious(g).radius.values, [0.5, 1.5])

        def bank(tag, p):
            x, y = p.T
            return dict(
                SkyDirection=np.c_[
                    np.sin(x) * np.cos(y), np.sin(y), np.cos(x) * np.cos(y)
                ],
                visibility=(x < 0.5).astype(int),
            )

        mat = z.differential(
            bank, "flat", np.array([[0, 0], [0.5, 0]]), np.full(2, 1.0e-5)
        )
        close(mat[0], np.eye(3, 2), atol=2.0e-11)
        self.assertTrue(np.isnan(mat[1]).all())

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

    def test_extent_exchange(self):
        from types import SimpleNamespace

        # Two local maps have lengths 2x and 1-x on the horizontal cut.
        xy = z.CENTER + np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]])
        mesh = z.w.Mesh((6 * xy).astype(int), [1, 1, 0])
        tree = z.e.c.cKDTree(xy)
        field = SimpleNamespace(
            m=mesh,
            z=xy,
            trees=[(np.arange(3), tree)],
            grid=np.arange(3),
            usable=np.ones(3, bool),
            mat=np.array([2 * np.eye(2), np.eye(2), np.eye(2)]),
        )
        cuts = z.breaks(field, 0)
        self.assertLess(np.min(abs(cuts - 1 / 3)), 1.0e-12)
        eq(z.end(0), 64.0)
        close(z.radial(2, [1.0]), [[63.5, 48.5]])

    def test_live_guard(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        (root / "lock").write_text("")
        (root / "controls.exit").write_text("0")
        with (
            patch.multiple(z, ROOT=root, BC=root),
            patch.object(z.sys, "argv", ["study", "scan"]),
            self.assertRaisesRegex(ValueError, "Explicit --live"),
        ):
            z.main()


if __name__ == "__main__":
    unittest.main()
