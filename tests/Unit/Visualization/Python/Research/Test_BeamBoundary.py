# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamBoundary as w


class TestBoundary(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(w.c.d.offline())

    def test_study_gains(self):
        from unittest.mock import patch

        rows = []
        for n in (1, 2, 3):
            y = np.zeros((8, len(w.NAMES)), int)
            y[:, 9] = 1
            rows.append(
                (
                    n,
                    dict(
                        y=y,
                        reason=y * 0,
                        updated=y * 0,
                        counts=np.zeros((len(w.NAMES), 4), int),
                        launch=np.zeros((8, 3)),
                        index=np.arange(8) * 2 * n * n,
                    ),
                )
            )
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(w, "stages", return_value=rows),
            patch.object(w, "reference", return_value=np.ones(24, int)),
        ):
            out = Path(tmp) / "data"
            w.analyze(out)
            scores = w.pd.read_csv(out / "matrix.csv").query(
                "pair == 'interaction'"
            )
            eq(scores.gain.values, [8, 8, 8])
            close(scores["mean"], 1.0e6 / (12260 * 2 * np.arange(1, 4) ** 2))

    def test_foreign_archive(self):
        from unittest.mock import patch

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.object(w, "ROOT", root))
        (root / "complete").mkdir()
        (root / "complete/file").write_text("changed")
        w.b.seal(
            root / "complete.json",
            dict(geometry="stale", files=dict(file="old")),
        )
        w.b.seal(root / "geometry.json", dict(views={}))
        for action in (w.screening, w.audit):
            with self.assertRaises(AssertionError):
                action(root / "unpublished")
        (root / "protocol.lock").write_text(
            "old " + str(root / "complete/file")
        )
        with self.assertRaises(AssertionError):
            w.controls(root / "unpublished")
        self.assertFalse((root / "unpublished").exists())

    def test_scene_owners(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.object(w, "ROOT", root))
        (root / "protocol.lock").write_text("")
        grid = np.array([[0, 0], [6, 0], [0, 6], [6, 6]])
        xy = grid / 6
        index = SimpleNamespace(
            column=xy[:, 0], line=xy[:, 1], rows=dict(PixelOffset=xy * 0)
        )
        search = SimpleNamespace(
            fs=[SimpleNamespace(index=index)],
            first=4,
            label=np.array([0, 1, 0, 1]),
            keys=np.c_[[0, 1, 128, 129], np.zeros(4, int)],
            off=xy * 0,
            xy=xy,
            priority=np.arange(4),
            tree=w.cKDTree(xy),
        )
        p = dict(
            ids=np.array([0]),
            nodes=np.array([[0.25, 0.25], [2.0, 2.0]]),
            w=np.array([0.75, 0.25]),
        )
        arms = {name: np.arange(4) for name in w.FIX}
        with patch.object(
            w, "foundation", return_value=(p, search, grid, arms)
        ):
            w.prepare()
            saved = w.b.read(root / "initial60_B.json")
            close([saved["mixed"], saved["outside"]], [0.75, 0.25])
            digest = w.b.read(root / "initial.json")["digest"]
            w.b.seal(root / "controls.json", dict(initial=digest))
            from unittest.mock import Mock

            orders = {k: (v[0], 0) for k, v in w.ORDERS.items()}
            with (
                patch.object(w, "ORDERS", orders),
                patch.object(w.x, "read", return_value=(dict(old=[]), None)),
                patch.object(w.x, "archived"),
                patch.multiple(
                    w.b.rt, initialize=Mock(), num_threads=Mock(return_value=6)
                ),
            ):
                w.tangents()
                w.seal_mesh()
                eq(w.b.read(root / "orders60.json")["new"], 0)
                eq(w.frozen(60).orders["init"], digest)
            sc = w.frozen(60)
            offsets = np.array([[0.5, 0.25], [0.75, 0.25]])
            eq(w.direct(sc, 0, offsets), np.tile([[0], [1]], (1, len(w.NAMES))))
            eq(sc.predict(0, offsets, True)[1], 0)
            import matplotlib.pyplot as plt
            from matplotlib.figure import Figure

            sc.orders["orders"]["E52+V14"]["history"] = [
                dict(key=[3, 0], ends=[[0, 0], [6, 0]], label=1)
            ]
            with (
                patch.object(w, "frozen", return_value=sc),
                patch.object(
                    Figure,
                    "savefig",
                    autospec=True,
                    side_effect=OSError("plot"),
                ) as plot,
            ):
                with self.assertRaisesRegex(OSError, "plot"):
                    w.figures(root / "figures")
                fig = plot.call_args.args[0]
                plt.close(fig)
                close(fig.axes[2].lines[0].get_xdata(), [0.0, 0.5])
                self.assertTrue(fig.axes[0].yaxis_inverted())

            (root / "complete90").mkdir()
            (root / "results").mkdir()
            g = dict(
                ids=np.array([0]),
                pop=np.array([0]),
                xy=np.tile(offsets, (1, 8, 1, 1)),
            )
            np.savez(
                root / "complete90/90_1.npz",
                labels=np.broadcast_to([0, 1], (7, 1, 8, 2)),
            )
            np.save(root / "results/90_1.npy", np.ones((1, 8, 2)))
            with (
                patch.multiple(w.x, ROOT=root, ANGLES=[90]),
                patch.object(w.l, "STAGES", [1]),
                patch.object(w.a, "ROOT", root),
                patch.object(w.a, "load_geometry", return_value=g),
            ):
                w.complete(root / "complete")
                scores = w.pd.read_csv(root / "complete/scores.csv").query(
                    "metric == 'loss'"
                )
                close(scores["mean"], 0.5)

    def test_invalid_history(self):
        base = w.Mesh([[0, 0], [6, 0], [0, 6]], [0, 1, 0])
        fixed = w.mesh_order(base, [dict(edge=[0, 2], label=-1)])
        eq(base.valid, [True])
        eq(fixed.valid, [False])
        limits = w.intervals(np.arange(8.0))
        close(limits["mean"], 3.5)
        self.assertGreater(limits["adjHi"], limits["hi"])
        data = dict(
            RayStatus=np.full(2, w.v.ESCAPED),
            BeamReason=np.array([0, 3]),
            CentralValid=np.ones(2),
            SkyDirection=np.tile([0.0, 0.0, 1.0], (2, 1)),
        )
        eq([w.trusted(data, i) for i in range(2)], [1, -1])

    def test_offline_destinations(self):
        import sys
        from unittest.mock import patch

        for name, action, folder in [
            ("controls", "controls", "diagnosis2"),
            ("complete", "complete", "complete"),
            ("screen", "screening", "screen"),
            ("score", "analyze", "results"),
            ("audit", "audit", "results"),
            ("figures", "figures", "figures"),
        ]:
            with (
                patch.object(sys, "argv", ["study", name]),
                patch.object(w, action) as call,
            ):
                w.main()
                call.assert_called_once_with(w.ROOT / folder)

    def test_request_and_scatter(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        from Test_BeamValidation import FakeReferenceTracer

        study = w
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))

        def replace(module, **values):
            self.stack.enter_context(patch.multiple(module, **values))

        replace(study, ROOT=root)
        replace(study.l, ROOT=root / "cache", OLD=root / "cache")
        (root / "cache").mkdir()
        seal = study.b.seal
        fp = study.v._sha256(study.v.ray_key("synthetic"))
        seal(root / "cache/sample.json", dict(chunks=[]))
        seal(root / "cache/manifest.json", dict(chunks=[], fingerprint=fp))
        path = root / "stage8.npz"
        launch = np.array([[2.0, 0.0, 0.0], [1.0, 0.25, 0.0], [2.0, -0.0, 0.0]])
        np.savez(path, launch=launch, y=np.zeros(3))
        row = dict(n=8, sha=study.sha(path))
        replace(
            w.x,
            ROOT=root / "cache",
            baseline=lambda angle: SimpleNamespace(metadata={}),
        )
        replace(w.b, key=lambda meta: "synthetic")
        (root / "protocol.lock").write_text("")
        initial = seal(
            root / "initial.json",
            dict(protocol=w.sha(root / "protocol.lock"), files={}),
        )
        seal(root / "controls.json", dict(initial=initial["digest"]))
        geometry = seal(root / "geometry.json", dict(views={}))
        seal(
            root / "predictions.json",
            dict(
                geometry=geometry["digest"],
                files=[row],
                folder=".",
                methods=w.NAMES,
            ),
        )

        study.request()
        m, req, missing, _ = study.checked()
        eq(m["cap"], 2)
        eq(missing, launch[[1, 0]])
        self.assertFalse(np.signbit(missing[:, 1]).any())
        tracer = FakeReferenceTracer(
            overrides={1: (study.v.CAPTURED, False), 2: (study.v.ESCAPED, True)}
        )
        replace(
            study.b.rt,
            initialize=lambda num_threads: None,
            num_threads=lambda: 6,
        )
        replace(w.x, live=lambda angle, beam: (None, tracer))
        study.ordinary(False)
        study.ordinary(True)
        eq(tracer.num_rays, 2)
        eq(study.reference(root), [1, 0, 1])
        with self.assertRaises(ValueError):
            study.ordinary(False)
        path.write_bytes(b"stale")
        with self.assertRaises(AssertionError):
            study.checked()

    def test_triangle_limits(self):
        tri = np.array([[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]])
        affine = np.array([[0.0, 0.0, 1.0, 0.0, 0.0, 1.0]])
        pts = np.array(
            [
                [x, 0.0]
                for x in (
                    0.0,
                    np.nextafter(1.0, 0.0),
                    1.0,
                    np.nextafter(1.0, 2.0),
                    1.01,
                )
            ]
        )
        kernels = (w.locate, w.distance, w.predict_tri)
        for locate, distance, predict in (
            kernels,
            tuple(getattr(fn, "py_func", fn) for fn in kernels),
        ):
            eq(locate(pts, *w.spatial(tri), affine), [0, 0, 0, 0, -1])
            close(distance(pts, tri[:, :2]), [0, 0, 0, 0, 0.01], atol=1.0e-15)
            y, reason, fine = predict(
                np.array([0, 0, 0, 1, -1]),
                pts,
                np.array([1, 0, -1, 1, 0]),
                affine,
                np.array([[-1.0, 1.0, 1.0]]),
                np.array([True, False]),
                np.array([True, False]),
            )
            eq(y, [0, 1, -1, 1, 0])
            eq(reason, [0, 0, 3, 2, 1])
            eq(fine, [True, True, False, False, False])
        eq(w.rayfile(dict(id=12)).name, "ordinary_0012.h5")

    def test_mesh(self):
        pts = np.array([[0, 0], [6, 0], [0, 6], [6, 6]])
        y = np.array([0, 1, 0, 1])
        mesh = w.Mesh(pts, y)
        for p in itertools.permutations(range(4)):
            m = w.Mesh(pts[list(p)], y[list(p)])
            eq(m.digest, mesh.digest)
        eq(w.Mesh(np.vstack((pts, pts[0])), np.r_[y, 0]).digest, mesh.digest)
        invalid = w.Mesh(np.vstack((pts, pts[0])), np.r_[y, 1])
        self.assertTrue((~invalid.valid).all())
        eq(len(w.Mesh([[0, 0], [1, 0], [2, 0]], [0, 1, 0]).tri), 0)
        z = np.array(
            [[0.0, 0.0], [0.5, 0.5], [0.51, 0.51], [1.0, 1.0], [1.1, 0.0]]
        )
        base = np.zeros(5, int)
        eq(mesh.classify(z, base), ([0, 0, 1, 1, 0], [0, 0, 0, 0, 1]))
        eq(mesh.find(z)[1], 0)
        mesh.adjust({}, [])
        eq(mesh.classify(z, base)[0], [0, 0, 1, 1, 0])
        mesh.adjust({(0, 3): [[0.0, 0.0], [0.5, 0.5]]}, [])
        eq(
            mesh.classify(
                np.array([[0.25, 0.25], [0.3, 0.3]]), np.zeros(2, int)
            )[0],
            [0, 1],
        )
        mesh.adjust({}, [(0, 3)])
        eq(mesh.classify(z, base)[1], [2, 2, 2, 2, 1])
        eq(w.Mesh(pts, [1] * 4).classify(z, base)[0], [1, 1, 1, 1, 0])
        close(w.distance(z, w.segments(m, 0))[:3], [0.5, 0, 0.01])
        close(w.distance(z, w.segments(m, 1))[:3], [0.5, 0, 0.01])
        # The nearest owner stays captured but the triangle predicts sky.
        tri = w.Mesh([[0, 0], [12, 0], [0, 6]], [0, 1, 1])
        xy = np.array([[0.8, 0.3]])
        eq(np.argmin(np.linalg.norm(xy - tri.xy, axis=1)), 0)
        eq(tri.classify(xy, np.array([0]))[0], 1)

    def test_bracket(self):
        e = {
            (0, 2): dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)]),
            (0, 1): dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)]),
        }
        eq(w.pick(e), (0, 1))
        it = e[(0, 1)]
        for i in range(5):
            mid = tuple(np.mean(it["ends"], axis=0))
            w.update(it, mid, int(mid[0] > 0.37))
            close(np.ptp(it["ends"], axis=0)[0], 2.0 ** (-i - 1))
            self.assertLessEqual(
                abs(np.mean(it["ends"], axis=0)[0] - 0.37), 2.0 ** (-i - 2)
            )
        eq(w.pick(e), (0, 2))
        w.update(e[(0, 2)], (0.5, 0.0), -1)
        eq(w.pick(e), (0, 1))
        # True boundary .51, captured midpoint moves nearest cut to .75.
        self.assertGreater(abs(0.75 - 0.51), abs(0.5 - 0.51))
        eq(w.encode((-3.0, 0.0)), (0, -0.5, 0.0))
        eq(w.encode((3.0, 0.0)), (1, -0.5, 0.0))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "step.json"
            eq(w.journal(path, dict(key=1)), w.journal(path, dict(key=1)))
            with self.assertRaises(AssertionError):
                w.journal(path, dict(key=2))

    def test_sampling(self):
        eq(w.choose(20, 6), w.choose(20, 6))
        pop = np.arange(40.0).reshape(5, 8)
        samples = [
            pop[list(ids)] for ids in itertools.combinations(range(5), 3)
        ]
        close(
            np.mean([w.covariance(s, 5) for s in samples], axis=0),
            np.cov([s.sum(0) * 5 / 3 for s in samples], rowvar=False, ddof=0),
        )
        eq(w.covariance(pop, 5), 0)
        result = w.uncertainty(pop[0], np.zeros((8, 8)))
        close(result["se"], pop[0].std(ddof=1) / np.sqrt(8))
        d = dict(
            mean=2.0,
            se=0.1,
            adjLo=1.0,
            adjHi=3.0,
            lo=1.8,
            hi=2.2,
            lower=2.0,
            upper=2.0,
        )
        eq(w.decision(d, d, 0)["status"], "improvement")
        eq(w.decision(d, dict(d, mean=1.0), 0)["status"], "inconclusive")
        for i, j, k in itertools.product((0, 1), repeat=3):
            eq(abs(i - k) - abs(j - k), (j - i) * (2 * k - 1))
        with self.assertRaises(AssertionError):
            w.b.rt.initialize()

    def test_geometry_and_localization(self):
        vertices = [[0, 0], [6, 0], [0, 6], [6, 6]]
        mesh = w.Mesh(vertices, [0, 1, 0, 1])
        nodes = w.l.sample(8, 0, 0)
        eq(nodes, w.l.sample(8, 0, 0))
        base = np.zeros(len(nodes), int)
        pred = mesh.classify(nodes, base)[0]
        eq(pred, w.brute(mesh, nodes, base))
        eq(
            pred,
            np.concatenate(
                [
                    mesh.classify(chunk, np.zeros(len(chunk), int))[0]
                    for chunk in np.array_split(nodes, 9)
                ]
            ),
        )
        p = dict(
            ids=np.array([0]),
            nodes=np.array([[0.5, 0.5], [0.3, 0.5], [-0.1, 0.1]]),
            w=np.array([0.25, 0.5, 0.25]),
        )
        weights, mass, outside, invalid = w.order_weights(mesh, p)
        close(
            [sum(weights.values()), mass.sum(), outside, invalid],
            [0.75, 0.75, 0.25, 0],
        )
        before = w.state(mesh, weights)
        after = w.state(mesh, weights)
        edge = w.pick(after)
        w.update(after[edge], (3.0, 3.0), 1)
        eq(before[edge]["depth"], 0)
        eq(after[edge]["depth"], 1)
        unknown = np.full(len(nodes), -1)
        eq(mesh.classify(nodes, unknown), (unknown, np.full(len(nodes), 3)))
        for i, j, ref in itertools.product((0, 1), repeat=3):
            labels = np.stack([np.full(len(nodes), i), pred, j + base], axis=1)
            need = w.x.needed(labels)
            loss = abs(labels - ref)
            eq(
                (loss[:, 0] - loss[:, 1]).sum(),
                (loss[need, 0] - loss[need, 1]).sum(),
            )
        shared = np.array([[0.25, 0.25], [0.26, 0.26]])
        mesh.adjust({(0, 3): [[0.0, 0.0], [0.5, 0.5]]}, [])
        for face in (0, 1):
            eq(
                mesh.classify(shared, np.zeros(2, int), np.full(2, face))[0],
                [0, 1],
            )

    def test_limits(self):
        pts = np.array([[0, 0], [6, 0], [0, 6], [6, 6]])
        xy = pts / 6

        def curved(z):
            return (z[:, 0] > 0.5 + 0.25 * z[:, 1] * (1 - z[:, 1])).astype(int)

        def island(z):
            return (np.linalg.norm(z - 0.5, axis=1) < 0.1).astype(int)

        def folds(z):
            return np.logical_xor(
                z[:, 0] > 0.7, (z[:, 0] > 0.1) & (z[:, 0] < 0.3)
            ).astype(int)

        for rule, point in [
            (curved, [0.53, 0.5]),
            (island, [0.5, 0.5]),
            (folds, [0.2, 0.0]),
        ]:
            m = w.Mesh(pts, rule(xy))
            point = np.array([point])
            self.assertNotEqual(
                m.classify(point, np.zeros(1, int))[0][0], rule(point)[0]
            )
        item = dict(weight=1, depth=0, ends=[(0.0, 0.0), (1.0, 0.0)])
        w.update(item, (0.5, 0.0), folds(np.array([[0.5, 0.0]]))[0])
        eq(item["ends"][0], (0.5, 0.0))
        self.assertLess(0.3, item["ends"][0][0])
        eq(w.pick({}), None)

    def test_reuse_and_interruption(self):
        eq(len(w.choose(524289)), 524288)
        keys = np.array([[1.0, 0.25, 0.0], [1.0, 0.25, 0.0], [2.0, -0.25, 0.0]])
        unique, occ = w.l.dedup(keys)
        eq(len(unique), 2)
        eq(unique[occ], keys)
        with self.assertRaises(ValueError):
            w.c.enforce([dict(id=0, count=3)], 2)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.h5"
            self.assertTrue(w.x.pending(path, False))
            w.b.reserve(path, 1, 1, "test")
            with self.assertRaises(ValueError):
                w.x.pending(path, True)
            path.touch()
            self.assertFalse(w.x.pending(path, True))
            with self.assertRaises(ValueError):
                w.x.pending(path, False)
            log = Path(tmp) / "selection.json"
            w.journal(log, dict(state="before", edge=[0, 1]))
            with self.assertRaises(AssertionError):
                w.journal(log, dict(state="after", edge=[0, 1]))
        eq(
            w.l.signed(np.array([0]), np.array([1]), np.array([-1]))["low"],
            [-1],
        )

    def test_causal_replay(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        grid = np.array([[0, 0], [6, 0], [0, 6], [3, 0]])
        search = SimpleNamespace(
            keys=np.array([[0, 0], [1, 0], [128, 0], [1, 1]]),
            off=np.array([[0, 0], [0, 0], [0, 0], [-0.5, 0]]),
            label=np.array([0, 1, 0, 1]),
        )
        mesh = w.Mesh(grid[:3], search.label[:3])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.stack.enter_context(patch.object(w, "ROOT", root))
            self.stack.enter_context(
                patch.object(
                    w, "ORDERS", {"first": ("B", 1), "second": ("B", 1)}
                )
            )
            self.stack.enter_context(
                patch.object(w, "check_initial", return_value="locked")
            )
            self.stack.enter_context(
                patch.object(
                    w,
                    "foundation",
                    return_value=({}, search, grid, {"B": np.arange(3)}),
                )
            )
            self.stack.enter_context(
                patch.object(w.x, "read", return_value=({"old": []}, {}))
            )
            self.stack.enter_context(
                patch.object(w.x, "archived", return_value=None)
            )
            w.b.seal(
                root / "initial60_B.json",
                dict(topology=mesh.digest, weights=[[0, 2, 1.0]]),
            )
            w.orders(60)
            w.orders(60, True, True)
            result = w.b.read(root / "orders60.json")
            eq(result["new"], 0)
            for item in result["orders"].values():
                eq(item["count"], 1)
                eq(item["history"][0]["source"], "archive")
            old = SimpleNamespace(
                launch_rows=[0],
                arrays=dict(
                    RayIndex=[1],
                    PixelOffset=[[-0.5, 0]],
                    SampleId=[42],
                    RayStatus=[w.v.ESCAPED],
                    BeamReason=[0],
                    CentralValid=[1],
                    SkyDirection=np.array([[0.0, 0.0, 1.0]]),
                ),
            )
            with (
                patch.object(w.x, "read", return_value=({"old": [0]}, {})),
                patch.object(w.x, "archived", return_value=old),
            ):
                with self.assertRaises(AssertionError):
                    w.orders(60, True, True)
            search.label[3] = 0
            with self.assertRaises(AssertionError):
                w.orders(60, True, True)

    def test_missing_parent(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        # The complete view requires 27 parents before accepting a mesh.
        with (
            patch.object(
                w.x, "frames", return_value=(dict(ids=[0]), [], [], [])
            ),
            patch.object(w.x, "Search"),
            patch.object(w.x, "read", return_value=({}, {})),
            patch.object(
                w.x, "baseline", return_value=SimpleNamespace(metadata={})
            ),
            patch.object(w.b, "orientation"),
            self.assertRaises(AssertionError),
        ):
            w.foundation(90)

    def test_bracket_orientation(self):
        mesh = w.Mesh([[0, 0], [6, 0], [0, 6]], [1, 0, 0])
        state = w.state(mesh, {(0, 2): 1.0})
        eq(state[0, 2]["ends"], [[6, 0], [0, 0]])


if __name__ == "__main__":
    unittest.main()
