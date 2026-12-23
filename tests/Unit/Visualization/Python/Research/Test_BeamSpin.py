# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDirections as e
from spectre.Visualization import BeamSpin as d
from spectre.Visualization import RenderBeams as rb


class TestTransferStudy(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(d.c.d.offline())

    def test_preflight_refusal(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        (root / "control.exit").write_text("1")
        with (
            patch.object(d, "ROOT", root / "run"),
            self.assertRaises(AssertionError),
        ):
            d.controls()
        ids = [[1, 2, 0.0, 0.0], [1, 2, 0.25, 0.0]]
        with (
            patch.object(
                d.b, "planned", return_value=dict(identities=ids, keys=[1, 2])
            ),
            patch.object(d.b, "load_base"),
            patch.object(d.b, "acquire") as beam,
        ):
            with self.assertRaises(AssertionError):
                d.tangents()
            beam.assert_not_called()

    def test_sparse_screen(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        bank = root / "bank"
        bank.mkdir()
        (bank / "lock").write_text("")
        (root / "protocol.lock").write_text("")
        d.seal(root / "manifest.json", dict(fingerprint="old"))
        mesh = d.w.Mesh([[0, 0], [6, 0], [0, 6]], [0, 1, 0])
        search = SimpleNamespace(
            label=np.array([0, 1]),
            owners=lambda p, x: np.tile([0, 1], (len(x), 1)),
        )
        with (
            patch.multiple(d, ROOT=root, BANK=bank),
            patch.object(d.w, "ROOT", root),
            patch.object(d.l, "STAGES", [2]),
            patch.object(
                d,
                "meshes",
                return_value=(
                    np.array([0]),
                    np.array([True]),
                    [mesh] * 4,
                    search,
                    [],
                ),
            ),
            patch.multiple(
                d.b,
                scene=lambda: dict(cacheKey="fresh"),
                planned=lambda: dict(digest="plan"),
                pop=lambda: None,
                load_base=lambda: None,
                study=lambda a, b: None,
            ),
        ):
            d.screen()
            m, req, keys, grids = d.checked()
            eq(m["unique"], 64)
            eq(grids[0]["counts"].sum(1), [64] * 6)
            eq(keys[req["occ"]], grids[0]["launch"])
            (bank / "lock").write_text("stale")
            with self.assertRaises(AssertionError):
                d.audit()

            eq(grids[0]["y"][:, [0, 3]], np.tile([0, 1], (64, 1)))

    def test_prefix_replay(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        p = dict(
            parent=np.array([129]),
            E=np.array([True]),
            distance=np.ones((1, 512)),
            EFlag=np.ones((1, 512), bool),
        )
        beams = SimpleNamespace(
            arrays=dict(
                RayIndex=np.array([0]),
                PixelOffset=np.zeros((1, 2)),
                SampleId=np.array([0]),
            )
        )
        d.seal(root / "population.json", dict(version=1))
        d.seal(root / "round.json", dict(parents=1))

        def population():
            self.assertIs(d.b.load_base(), beams)
            eq(d.b.scene()["tag"], 3)
            np.savez(d.b.ROOT / "population.npz", **p)

        settings = SimpleNamespace(request_digest="abc")
        with (
            patch.object(d, "ROOT", root),
            patch.multiple(
                d.b,
                load_base=lambda *args: beams,
                scene=lambda: dict(tag=3),
                check_round=lambda plan: 1,
                pop=lambda: p,
                population=population,
            ),
            patch.multiple(
                d.f,
                plan_refinement=lambda b: settings,
                read_plan=lambda p: settings,
            ),
        ):
            d.plan()
            plan = d.read(root / "plan.json")
            self.assertGreater(plan["K"], 0)
            eq(
                plan["keys"],
                sorted(plan["arms"]["E"]["order"], key=lambda q: (q[1], q[0])),
            )
            d.replay_plan()
            plan["K"] = -1
            (root / "plan.json").write_text(d.json.dumps(plan))
            with self.assertRaises(AssertionError):
                d.replay_plan()

    def test_observer_orientation(self):
        # Orthogonalize the Cartesian directions in the observer rest frame.
        spin = 0.9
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
        close(d.orientation(meta, a), basis)
        from unittest.mock import Mock

        ref = Mock(options={}, stencil={})
        meta.update(AbsTol=1.0e-9, RelTol=1.0e-9, IntegrationTime=500)
        ref.metadata.return_value = meta
        self.stack.enter_context(
            patch.object(d.v, "ReferenceRayTracer", return_value=ref)
        )
        self.stack.enter_context(
            patch.object(d.f, "AnalyticBeamTracer", return_value="beam")
        )
        bg = self.stack.enter_context(patch.object(d.rt, "KerrSchild"))
        self.stack.enter_context(
            patch.object(
                d.b,
                "scene",
                return_value=dict(metadata={}, cacheKey="Background=old"),
            )
        )

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        with (
            patch.multiple(
                d,
                ROOT=root,
                lock=Mock(return_value="locked"),
                key=Mock(return_value="Background=new"),
            ),
            patch.multiple(
                d.rt, initialize=Mock(), num_threads=Mock(return_value=6)
            ),
        ):
            d.seal(root / "controls.json", dict(protocol="locked"))
            d.scene()
            eq(d.read(root / "scene.json")["changes"], dict(Background="new"))
        bg.assert_called_once_with(mass=1.0, spin=[0.0, 0.0, spin])
        for k in "TXYZ":
            meta["CameraRight" + k] *= -1
        with self.assertRaises(AssertionError):
            d.orientation(meta, a)

    def test_sparse_draws(self):
        from Test_BeamValidation import FakeReferenceTracer

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.object(d, "ROOT", root))
        keys = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
        fp = d.v._sha256("ray")
        grids = [
            dict(
                y=np.tile([0, 1, 1, 0, 1, 1], (8, 1)),
                why=np.zeros((8, 6)),
                index=np.arange(8) * 2 * n * n,
                counts=np.array([[8], [8]]),
            )
            for n in d.l.STAGES
        ]
        m = dict(
            fingerprint=fp,
            rayKey="ray",
            digest="seal",
            cap=2,
            unique=2,
            parents=1,
            chunks=d.x.chunks(keys, fp),
        )
        req = dict(selected=np.arange(2), occ=np.tile([0, 1], 12))
        tracer = FakeReferenceTracer(
            overrides={p: (d.v.ESCAPED, True) for p in [1, 2]}
        )
        self.stack.enter_context(
            patch.object(d, "checked", return_value=(m, req, keys, grids))
        )
        self.stack.enter_context(
            patch.object(d.b, "acquire", return_value=(None, tracer))
        )
        d.ordinary(False)
        d.ordinary(True)
        eq(tracer.num_rays, 2)
        d.score()
        scores = d.pd.read_csv(root / "results/scores.csv")
        close(
            scores.query("pair=='B0-B1'").gainPPM.values,
            [1.0e6 / (2 * n * n) for n in d.l.STAGES],
        )
        eq(scores.query("pair=='interaction'").gainRaw.values, [0] * 3)

    def test_canonical_diagonal(self):
        from matplotlib.figure import Figure

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.object(d, "ROOT", root))
        points = np.array([[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]])
        search = SimpleNamespace(
            xy=points,
            off=points * 0,
            label=np.array([0, 1, 1, 0]),
            index=[np.arange(4)] * 2,
        )
        pop = dict(parent=np.array([0, 129, 6020]), mask=np.zeros(128 * 96))
        self.stack.enter_context(
            patch.multiple(
                d.b,
                pop=lambda: pop,
                planned=lambda: dict(K=0, identities=[]),
                load_base=lambda: None,
                study=lambda a, b: None,
            )
        )
        self.stack.enter_context(
            patch.object(d.r, "union_frame", return_value=None)
        )
        self.stack.enter_context(
            patch.object(d.x, "Search", return_value=search)
        )
        ids, keep, models, _, stats = d.meshes()
        eq(keep, [True, True, False])
        eq([s["changed"] for s in stats], [1, 1])
        with patch.object(Figure, "savefig", autospec=True) as save:
            d.diagram()
            axes = save.call_args.args[0].axes
            eq(
                [ax.get_title() for ax in axes],
                ["Canonical", "Opposite diagonal"],
            )
            self.assertFalse(
                np.array_equal(
                    axes[0].collections[0].get_segments(),
                    axes[1].collections[0].get_segments(),
                )
            )

    def test_stage_lock(self):
        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        self.stack.enter_context(patch.multiple(d, ROOT=root, BANK=root))
        (root / "protocol.lock").write_text("")
        d.seal(
            root / "scene.json", dict(protocol=d.sha(root / "protocol.lock"))
        )
        with self.assertRaisesRegex(ValueError, "unknown"):
            d.stage("unknown", False)
        (root / "lock").write_text("stale")
        d.seal(root / "manifest.json", dict(fix="wrong"))
        with self.assertRaises(AssertionError):
            d.stage("verify", False)

    def test_prediction_order(self):
        mesh = d.w.Mesh([[0, 0], [6, 0], [0, 6]], [0, 1, 0])
        search = SimpleNamespace(
            owners=lambda p, x: np.array([[0], [1]]), label=np.array([0, 1])
        )
        y, why = d.predict(
            [mesh, mesh], search, 0, np.array([[0.75, 0.1], [2.0, 0.0]])
        )
        eq(y, [[0, 1, 1], [1, 1, 1]])
        eq(why, [[0, 0, 0], [0, 1, 1]])
        before = d.b.ROOT
        with d.active():
            eq(d.b.CENTERS, d.ROOT / "centers.h5")
            eq(d.rayfile(dict(id=3)).name, "ref0003.h5")
        eq(d.b.ROOT, before)

    def test_separation(self):
        p = d.camera(60).geometry()[0]
        close(p, [np.hypot(50, 0.9) * np.sin(np.pi / 3), 0, 25])
        self.assertGreater(abs(p[0] - d.b.camera(60).geometry()[0][0]), 1e-3)
        keys = np.array([[1.0, 0.0, 0.5]])
        self.assertNotEqual(
            d.v.launch_digest(keys, "spin9"), d.v.launch_digest(keys, "spin5")
        )
        plan = SimpleNamespace(
            batch=1,
            factor=3,
            filter_radius=2,
            eligible_parents=[1],
            num_requests=8,
            num_reused=1,
            requests=np.arange(32).reshape(8, 4),
            pixel_offsets=np.ones((8, 2)),
        )
        eq(d.b.check_round(plan), 1)
        plan.batch = 2
        with self.assertRaises(AssertionError):
            d.b.check_round(plan)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ref.h5"
            with self.assertRaises(ValueError):
                d.b.reserve(path, 3, 2, "key")
            d.b.reserve(path, 2, 2, "key")
            with self.assertRaises(ValueError):
                d.x.pending(path, True)
            with self.assertRaises(FileExistsError):
                d.b.reserve(path, 2, 2, "key")
            path.touch()
            self.assertFalse(d.x.pending(path, True))
        for fn in [
            d.rt.initialize,
            d.rt.KerrSchild,
            d.rt.trace_beams,
            d.rt.trace_reference_rays,
        ]:
            with self.assertRaises(AssertionError):
                fn()
        eq(d.sample(8, 2, 42), d.sample(8, 2, 42))
        self.assertFalse(
            np.array_equal(d.l.sample(8, 2, 42), d.sample(8, 2, 42))
        )
        pool = np.array([[1, 0], [2, 0], [3, 0]])
        args = (
            pool,
            np.array([[0.0, 0.0], [0.6, 0.0]]),
            np.ones(2),
            np.ones(2),
        )
        eq(d.b.greedy(*args, limit=1)[0], d.b.greedy(*args, limit=2)[0][:1])

    def test_mesh(self):
        pts = np.array([[0, 0], [0, 6], [6, 0], [6, 6]])
        labels = [0, 1, 1, 0]
        m = d.w.Mesh(pts, labels)
        with patch.object(d.w, "topology", d.opposite):
            alt = d.w.Mesh(pts, labels)
            eq(d.w.Mesh([[0, 0], [0, 1], [0, 2]], [1, 1, 1]).tri.shape, (0, 3))
        z = np.array([[0.5, 0.5], [0.25, 0.25], [1.2, 0.0]])
        base = np.array([0, 1, 1])
        eq(m.classify(z, base)[0], [0, 0, 1])
        eq(alt.classify(z, base)[0], [1, 0, 1])
        for obj in [alt, m]:
            eq(obj.classify(z, base)[0], d.w.brute(obj, z, base))
            eq(obj.classify(z, base)[1][-1], 1)
            for i in [0, 1]:
                eq(
                    obj.classify(z[:1], base[:1], np.array([i]))[0],
                    int(obj is alt),
                )
        ring = np.array(
            [
                [-5, 0],
                [-3, -4],
                [-3, 4],
                [0, -5],
                [0, 5],
                [3, -4],
                [3, 4],
                [5, 0],
            ]
        )
        for fn in [d.CANON, d.opposite]:
            eq(len(fn(ring)), 6)
            eq(fn(ring), fn(ring.copy()))
        tri = d.w.Mesh(pts[:3], [0, 1, 1])
        cuts = list(tri.bound.values())
        close(abs(d.w.cross(*cuts)), 0.25)
        flags = np.stack([m.classify(z, base)[0], alt.classify(z, base)[0]], 1)
        keep = d.x.needed(flags)
        diff = abs(flags[:, 0] - base) - abs(flags[:, 1] - base)
        eq(diff.sum(), diff[keep].sum())

    def test_sample(self):
        eq(d.select(10, 3), d.select(10, 3))
        eq(len(np.unique(d.select(524289))), 524288)
        # Enumerate every sample, including a key repeated across grids.
        samples = []
        covs = []
        for ids in itertools.combinations(range(5), 3):
            ids = np.array(ids)
            values, mat = d.expand(
                np.r_[ids, 2 * ids, 5],
                np.r_[np.arange(3), np.arange(3), -1],
                np.array([0, 0, 0, 9, 9, 9, 2]),
                5,
                3,
            )
            samples.append(values)
            covs.append(mat)
        close(np.mean(samples, 0)[[0, 9, 2]], [10, 20, 5])
        close(
            np.mean(covs, 0), np.cov(samples, rowvar=False, ddof=0), atol=1e-12
        )

    def test_directions(self):
        args = (
            np.array([[1, 2]]),
            np.array([[1.0, 2.0]]),
            np.array([[4, 5]]),
            np.array([[2, 1]]),
            3,
        )
        eq(e.nearest(*args), [1])
        eq(e.nearest(*args, np.array([[4.0, 0.2]])), [2])
        eq(e.nearest(*args, np.array([[4.0, np.inf]])), [1])
        field = e.Field.__new__(e.Field)
        field.m = d.w.Mesh([[0, 0], [0, 6], [6, 0], [6, 6]], [1, 0, 1, 1])
        field.grid = np.arange(4)
        field.z = field.m.xy
        field.lab = field.m.label
        field.xy = np.zeros((4, 2))
        field.off = field.z
        field.p = np.zeros(4, int)
        field.sid = np.arange(4)
        field.L = np.zeros(4)
        rows = dict(SkyDirection=np.tile([0.0, 0.0, 1.0], (4, 1)))
        maps = np.zeros((4, 2, 2))
        maps[:, 0, 0] = 1.0
        field.index = SimpleNamespace(
            classes=np.array(
                [rb._ESCAPED, rb._CAPTURED, rb._ESCAPED, rb._ESCAPED]
            ),
            rows=rows,
            footprints=dict(
                SkyMap=maps, Basis=np.tile(np.eye(3)[:2], (4, 1, 1))
            ),
        )
        pts = np.array([[0.4, 0.6], [0.0, 0.0]])
        for ids in ([0, 2, 3], [0, 2], [2], []):
            field.usable = np.isin(np.arange(4), ids)
            field.trees = [
                (pool, d.c.cKDTree(field.z[pool]))
                for pool in [np.arange(4), np.array(ids, int)]
            ]
            if not ids:
                with self.assertRaises(ValueError):
                    field.evaluate(0, pts)
                continue
            result = field.evaluate(0, pts)
            eq(result["lab"][0], [0, 1])
            eq(result["eligible"][0], len(ids) - 1)
            eq(result["direction"][1], np.tile([0, 0, 1], (4, 1)))
            if ids == [2]:
                eq(result["outside"][0], True)
                eq(result["owner"][0, 1:], 2)
                close(
                    result["direction"][0, 1], [np.sin(-0.6), 0, np.cos(-0.6)]
                )
        with self.assertRaises(AssertionError):
            e.hybrid(np.array([-1]), np.array([1]))
        eq(e.angle(np.eye(3)[0], np.eye(3)[1]), np.pi / 2)
        light = e.light(np.array([True, True, False]), np.eye(3))
        eq(light[:2, 0], 1.0)
        eq(light[2], 0.0)
        eq(light[:2, 1], (1 + np.eye(3)[:2]) / 2)
        # An R1 false sky adds white light against a true capture.
        eq((light[0, 0] - light[2, 0]).sum(), 3)
        u = np.tile([-1.0, 1.0], 4).reshape(1, 8, 1)
        close(e.paired_cross(u, u), [-1 / 7])
        close(e.pseudo(u, u).mean(1), [-1 / 7])
        close(e.pseudo(u, u), np.full((1, 8), -1 / 7))

    def test_parse_resume(self):
        import sys

        with (
            patch.object(sys, "argv", ["study", "round", "--resume"]),
            patch.object(d, "stage") as stage,
        ):
            with self.assertRaises(SystemExit) as error:
                d.main()
            self.assertEqual(error.exception.code, 2)
            stage.assert_not_called()
            sys.argv.append("--live")
            d.main()
            stage.assert_called_once_with("round", True)


if __name__ == "__main__":
    unittest.main()
