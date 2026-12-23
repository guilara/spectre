# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path

import numpy as np
from numpy.testing import assert_equal as eq
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamCombined as x


class TestCombined(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(x.c.d.offline())

    def test_study_gains(self):
        from unittest.mock import patch

        import matplotlib.pyplot as plt
        from matplotlib.figure import Figure

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        x.b.seal(root / "manifest.json", dict(chunks=[]))
        data = dict(
            ids=np.array([0]), C=np.array([[True]]), E=np.array([False])
        )
        # Include all draws, with 9923 corrected nodes at the finest stage.
        stages = []
        for n in x.l.STAGES:
            count = 16 * n * n
            lab = np.zeros((count, len(x.NAMES)), np.int8)
            lab[: min(count, 9923), 4] = 1
            stages.append(
                (
                    n,
                    dict(
                        index=np.arange(count),
                        labels=lab,
                        owner=lab,
                        first=1,
                        launch=np.zeros((count, 3)),
                        active=[True],
                    ),
                )
            )
        with (
            patch.object(x, "ROOT", root),
            patch.object(
                x,
                "reference",
                return_value=np.ones(
                    sum(len(q["index"]) for n, q in stages), int
                ),
            ),
            patch.object(x, "stages", return_value=stages),
            patch.object(x, "read", return_value=({}, data)),
        ):
            x.analyze(root / "results")
            stats = x.pd.read_csv(root / "results/estimates.csv")
            eq(
                stats.query("pair == 'E66 to E52+C14'").gain.values,
                [-1024, -4096, -9923],
            )
            with patch.object(
                Figure,
                "savefig",
                autospec=True,
                side_effect=OSError("disk full"),
            ) as save:
                with self.assertRaisesRegex(OSError, "disk full"):
                    x.figures()
                fig = save.call_args.args[0]
                plt.close(fig)
                eq(fig.axes[0].lines[0].get_xdata(), [14, 33, 52, 66])

    def test_fixed_statistics(self):
        from unittest.mock import patch

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        x.b.seal(root / "plans.json", dict(plans=[]))
        (root / "results").mkdir()
        truth = np.ones((1, 8, 2))
        np.save(root / "results/90_8.npy", truth)
        labels = np.zeros((5, 1, 8, 2))
        g = dict(
            pop=np.array([0]),
            ids=np.array([0]),
            labels=labels,
            dist=np.broadcast_to([0.1, 2.0], (2, 1, 8, 2)),
        )
        with (
            patch.multiple(x, ROOT=root, ANGLES=[]),
            patch.multiple(x.a, ROOT=root, STAGES=["90_8"]),
            patch.object(x.a, "audit"),
            patch.object(x.a, "localized"),
            patch.object(x.a, "load_geometry", return_value=g),
            patch.object(x.a, "references", return_value=(truth, [])),
        ):
            x.preflight()
            stats = x.pd.read_csv(root / "fixed.csv")
            eq(stats.query("metric == 'recall'")["mean"].item(), 0.5)

    def test_frozen_prefix(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        (root / "geometry").mkdir()
        x.b.seal(root / "geometry/lock.json", dict(version=1))
        beams = SimpleNamespace(
            metadata={},
            arrays=dict(
                RayIndex=np.array([0]),
                SampleId=np.array([0]),
                PixelOffset=np.zeros((1, 2)),
            ),
        )
        p = dict(
            ids=np.array([129]),
            C=np.array([[True]]),
            nodes=np.array([[0.17, 0.0]]),
            w=np.ones(1),
            dist=np.ones((1, 1)),
            E=np.array([False]),
            label=np.zeros(1),
            d1=np.ones(1),
        )
        old = [[6 * i, 6] for i in range(10, 76)]
        with (
            patch.object(x.a, "ROOT", root),
            patch.object(x, "ROOT", root),
            patch.object(x, "inputs", return_value=(beams, p, old, old)),
            patch.object(x.b, "key", return_value="fixture"),
        ):
            x.freeze()
            for angle in x.ANGLES:
                m, screen = x.read(angle)
                eq(m["missing"], [[7, 6]])
                eq(m["arms"]["E52+C14"]["order"], old[:52] + [[7, 6]])
                self.assertTrue(m["arms"]["E52+C14"]["saturated"])
                eq(screen["ids"], [129])
                with self.assertRaises(ValueError):
                    x.check_cost(m)
            with self.assertRaises(ValueError):
                x.preflight()
            x.b.seal(root / "preflight.json", dict(plans="stale"))
            for call in (x.tangent, x.screen):
                with self.assertRaises(AssertionError):
                    call(False) if call == x.tangent else call()
            (root / "results").mkdir()
            x.b.seal(root / "manifest.json", dict(chunks=[]))
            x.b.seal(root / "results/lock.json", dict(manifest="stale"))
            with self.assertRaises(AssertionError):
                x.verify(root / "audit")
            with (
                patch.object(x, "baseline", return_value=beams),
                patch.object(x.c.phase, "load", return_value=[0, 0, 0, "old"]),
                patch.object(x.b, "receipt"),
                patch.object(
                    x.r, "read_chunk", return_value=({"Seal": "old"}, {}, {})
                ),
            ):
                eq(x.archived(90), "old")
                with self.assertRaises(AssertionError):
                    x.frames(90)
            with (
                patch.object(x.b, "live", return_value=({}, "beam", "ray")),
                patch.object(x.b, "orientation"),
            ):
                eq(x.live(60, beams), ("beam", "ray"))

    def test_domains(self):
        p = dict(
            ids=np.array([1, 2, 3, 4, 10]),
            E=np.array([True, True, False, False, False]),
            C=np.array([[True], [False], [True], [False], [False]]),
        )
        fields = x.domains(p)
        for i, k in enumerate(("both", "Eonly", "Conly", "neighbor", "other")):
            eq(np.flatnonzero(fields[k]), [i])

    def test_request_and_scatter(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        from Test_BeamValidation import FakeReferenceTracer

        study = x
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
        replace(x.b, load_base=lambda: SimpleNamespace(metadata={}))
        protocol = seal(root / "protocol.json", dict(version=1))
        plans = []
        for angle in (60, 90):
            screen = root / f"screen{angle}.npz"
            np.savez(screen, ids=[1])
            plan = seal(
                root / f"plan{angle}.json",
                dict(
                    angle=angle,
                    protocol=protocol["digest"],
                    screen=x.sha(screen),
                    arms={"E52+C14": dict(K=66)},
                    union=[[0, 0]],
                    old=[[0, 0]],
                    ids=[],
                    missing=[],
                    cacheKey="synthetic",
                ),
            )
            plans.append(plan["digest"])
        digest = seal(root / "plans.json", dict(plans=plans))["digest"]
        (root / "fixed.csv").write_text("locked")
        seal(
            root / "preflight.json",
            dict(plans=digest, fixed=x.sha(root / "fixed.csv")),
        )
        (root / "tangent60.h5").write_bytes(b"synthetic")
        seal(
            root / "geometry.json",
            dict(
                plans=digest, tangent=x.sha(root / "tangent60.h5"), rows=[row]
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
        replace(x, live=lambda angle, beam: (None, tracer))
        study.ordinary(False)
        study.ordinary(True)
        eq(tracer.num_rays, 2)
        eq(study.reference(root), [1, 0, 1])
        with self.assertRaises(ValueError):
            study.ordinary(False)
        path.write_bytes(b"stale")
        with self.assertRaises(AssertionError):
            study.checked()

    def test_union_owners(self):
        from types import SimpleNamespace

        count = 128 * 96
        centers = np.c_[np.arange(count), np.zeros((count, 3))]
        ids = x.identities(
            [[2, 0]], SimpleNamespace(arrays=dict(SampleId=np.array([0])))
        )
        eq(ids[0, [0, 2, 3]], [0, 1 / 3, 0])
        frames = []
        for rows in (centers, np.vstack([centers, ids])):
            data = dict(
                RayIndex=rows[:, 0].astype(int),
                SampleId=rows[:, 1].astype(int),
                PixelOffset=rows[:, 2:],
            )
            index = SimpleNamespace(rows=data, classes=np.zeros(len(rows), int))
            frames.append(
                SimpleNamespace(
                    index=index,
                    central=np.full(len(rows), x.v.SKY),
                    central_flagged=np.zeros(len(rows), bool),
                )
            )
        search = x.Search(frames, ids, [[], [0]])
        offsets = np.array([[0.5, 0.0], [1 / 6, 0.0], [1 / 3, 0.0], [0.9, 0.0]])
        eq(
            search.owners(0, offsets)[:, :2],
            [[0, count], [0, 0], [0, count], [1, 1]],
        )
        for frame in frames:
            index = frame.index
            index.resolution = (128, 96)
            index.max_offset = 0.5
            index.rows["RayStatus"] = np.full(len(index.classes), x.v.ESCAPED)
            index.first = np.arange(count)
            index.count = np.ones(count, int)
            if len(index.classes) > count:
                # The appended off-center row belongs to parent zero.
                order = np.r_[0, count, 1:count]
                index.first[1:] += 1
                index.count[0] += 1
                for name in index.rows:
                    index.rows[name] = index.rows[name][order]
                search.index[1] = search.index[1][order]

            index.rows["SkyDirection"] = np.tile(
                [0.0, 0.0, 1.0], (len(index.classes), 1)
            )
            index.wrap = False
            index.column = index.rows["RayIndex"] % 128
            index.line = index.rows["RayIndex"] // 128
        expected = np.array([[0, count], [0, 0], [0, count], [1, 1]])
        search.oracle(0, offsets, expected)
        with self.assertRaises(AssertionError):
            search.oracle(0, offsets, expected[::-1])
        eq(x.rayfile(dict(id=7)).name, "ordinary_0007.h5")

    def test_selection(self):
        cut = 1 / 3
        eq(
            x.flag(
                np.array([0, 0, 0, -1, 1, 0]),
                np.array([cut, np.nextafter(cut, 0), np.nan, 0.1, 0.1, 0.1]),
                [False] * 5 + [True],
            ),
            [False, True, False, False, False, False],
        )
        self.assertFalse(x.l.outranks(1.0, 1.0, 2, 1))
        self.assertTrue(x.l.outranks(1.0, 1.0, 1, 2))
        eq(x.c.d.visible(np.array([x.v.FLAGGED_CROSSING])), -1)

    def test_oracle(self):
        keys = x.r.canonical_keys([[0, 1], [1, 0], [0, -1], [-1, 0], [0, 0]])
        z = np.array([[0.0, 0.0], [0.0, 0.0], [1 / 6, 0.0], [0.0, 1 / 6]])
        w = np.ones(4)
        base = np.ones(4)
        for prefix in ([], [[0, 0]], [[0, 0], [1, 0]]):
            order, gains, _ = x.placement(keys, z, w, base, prefix, 8)
            dist = base.copy()
            for pt in prefix:
                dist = np.minimum(
                    dist, x.r.squared_distances(z, np.array(pt) / 6)
                )
            for key, gain in zip(order, gains):
                values = x.r.dense_gains(keys, z, w, dist)
                eq(keys[np.argmax(values)], key)
                eq(values.max(), gain)
                dist = np.minimum(
                    dist, x.r.squared_distances(z, np.array(key) / 6)
                )
            eq(dist, 0)
            self.assertLess(len(order), 8)
            self.assertFalse(any(k in prefix for k in order))
            for saved_labels in ([0, 1], [1, 0]):
                eq(x.placement(keys, z, w, base, prefix, 8)[0], order)
        eq(x.placement(keys, z, w, base, [], 1)[0], [[0, 0]])
        eq(len(x.r.canonical_keys([[0, 0], [0, 0]])), 1)

    def test_sparse(self):
        base, e, mid, y, r = np.array(
            list(itertools.product((0, 1), repeat=5))
        ).T
        hit = x.needed(np.column_stack([base, e, mid, y]))
        self.assertTrue(np.any(hit & (e == base) & (y != base)))
        truth = np.where(hit, r, -1)

        def gain(a, b):
            g = x.transitions(a, b, truth, base)
            eq(g["gain"], abs(a - r) - abs(b - r))
            return g["gain"]

        eq(gain(e, y), gain(mid, y) - gain(mid, e))
        eq(x.l.BOUNDS[0, 1, -1], [-1, 1])
        eq(x.l.BOUNDS[0, 0, -1], [0, 0])
        eq(x.needed(np.array([[0, -1], [1, 1]])), [True, False])
        eq(
            x.b.h.variance(
                [(4, np.array([[1.0, 1.0], [0.0, 0.0]])), (1, np.ones((1, 2)))],
                5,
            )[0],
            0.6,
        )

    def test_end_to_end(self):
        # Two saved donors, one withheld E position and one shared C point.
        points = np.array(
            [[0.05, 0.0], [0.12, 0.0], [0.4, 0.0], [0.551, 0.0], [0.9, 0.0]]
        )
        base = np.array([[0, 0], [6, 0]])
        pool = x.r.canonical_keys([[1, 0], [2, 0], [3, 0], [4, 0]])

        def predict(keys, labels):
            distances = (
                (points[:, None, :] - np.array(keys)[None, :, :] / 6) ** 2
            ).sum(2)
            return np.array(labels)[distances.argmin(1)], distances.min(1)

        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [1, 0], axis=1))
        eq(mask, False)
        # A trusted escape just outside the captured region.
        base[1, 0] = 3
        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [0.5, 0], axis=1))
        eq(mask, False)
        points[1, 0] = 0.2
        baseline, d = predict(base, [0, 1])
        mask = x.flag(baseline, np.linalg.norm(points - [0.5, 0], axis=1))
        eq(np.flatnonzero(mask), [1])
        pool = pool[pool[:, 0] != 3]

        def choose(prefix):
            return x.placement(pool, points, mask.astype(float), d, prefix, 1)[
                0
            ]

        order = choose([])
        eq(order, [[1, 0]])
        eq(choose([[1, 0]]), [])
        # Availability of an omitted E row changes cost only.
        union = x.r.canonical_keys(order + [[1, 0]])
        eq(len(union), 1)
        for outcome in (0, 1):
            eq(choose([]), order)
            y, _ = predict(base.tolist() + order, [0, 1, outcome])
            truth = (points[:, 0] > 0.15).astype(int)
            selected = x.needed(np.column_stack([baseline, y]))
            result = x.transitions(
                baseline, y, np.where(selected, truth, -1), baseline
            )
            eq(result["gain"], abs(baseline - truth) - abs(y - truth))
        with self.assertRaises(ValueError):
            x.check_cost(dict(arms={"E52+C14": {"K": 65}}))
        with self.assertRaises(ValueError):
            x.check_cost(
                dict(arms={"E52+C14": {"K": 66}}, ids=list(range(180)))
            )

    def test_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "new.h5"
            launch = x.c.phase.launches([1], x.l.sample(8, 0, 1)[:5])
            m = dict(
                digest="seal", fingerprint=x.v._sha256("ray"), rayKey="ray"
            )
            ch = x.chunks(launch, m["fingerprint"])[0]
            with self.assertRaises(ValueError):
                x.chunks(launch, m["fingerprint"], 4)
            eq(x.l.run(path, m, ch, launch, FakeReferenceTracer), 5)
            eq(x.l.run(path, m, ch, launch, self.fail), 0)
            with self.assertRaises(AssertionError):
                x.l.run(path, dict(m, rayKey="other"), ch, launch, self.fail)
            self.assertFalse(x.pending(path, True))
            with self.assertRaises(ValueError):
                x.pending(path, False)
            path.unlink()
            with self.assertRaises(ValueError):
                x.pending(path, True)

    def test_mask_identity(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        beam = SimpleNamespace(metadata={}, arrays={})
        with (
            patch.object(x, "baseline", return_value=beam),
            patch.object(x.b, "orientation"),
            patch.object(x.r, "render_production"),
            patch.object(
                x.r, "frame_index", return_value=SimpleNamespace(mask_code=[0])
            ),
            patch.object(x.a.cal, "trusted_classes"),
            patch.object(
                x.l,
                "archive",
                return_value=(
                    dict(mask=[1]),
                    dict(keys=[], arms={"E": dict(order=[])}),
                    None,
                ),
            ),
            self.assertRaises(AssertionError),
        ):
            x.inputs(60)

    def test_secondary_statistics(self):
        from unittest.mock import Mock, patch

        root = Path(self.stack.enter_context(tempfile.TemporaryDirectory()))
        for obj in (x.c, x.a):
            self.stack.enter_context(patch.object(obj, "ROOT", root))
        (root / "results").mkdir()
        chunks = [dict(j=j, n=1, parent=0) for j in range(8)]
        x.b.seal(
            root / "protocol.json",
            dict(parents=[0], chunks=chunks, fingerprint="key", rayKey="ray"),
        )
        labels = np.ones((5, 1, 8, 2), int)
        xy = np.zeros((1, 8, 2, 2))
        g = dict(
            ids=np.array([0]),
            pop=np.array([0]),
            labels=labels,
            xy=xy,
            dist=np.ones((2, 1, 8, 2)),
        )
        np.save(root / "results/90_1.npy", labels[0])
        sky = np.tile([0.0, 0.0, 1.0], (2, 1))
        code = np.full(2, x.v.SKY)
        values = x.c.intensity(code, sky)
        flux = np.broadcast_to(0.25 * values[0], (8, 1, 7, 4, 3))
        np.savez(
            root / "offline.npz", parents=[0], banks=np.stack([flux, flux])
        )
        np.savez(root / "results/paired1.npz", Q=flux, R=flux[:, :, :1])
        data = dict(
            Launches=np.zeros((2, 3)),
            RayStatus=np.full(2, x.v.ESCAPED),
            Crossed=np.ones(2),
            SkyDirection=sky,
            Ambiguous=np.zeros(2),
            Grazing=np.zeros(2),
            DegeneratePole=np.zeros(2),
        )
        search = Mock()
        search.evaluate.return_value = dict(
            values=values,
            dist=np.ones(2),
            code=code,
            direction=np.tile([1.0, 0.0, 0.0], (2, 1)),
        )
        f = (
            dict(ids=np.array([0]), area=np.array([0.25])),
            [None] * 10,
            np.zeros((0, 4)),
            [[]] * 10,
        )
        with (
            patch.object(x, "frames", return_value=f),
            patch.object(x.c, "Search", return_value=search),
            patch.object(x.l, "STAGES", [1]),
            patch.object(x.a, "load_geometry", return_value=g),
            patch.object(x.c.phase, "path"),
            patch.object(x.c.phase, "validate", return_value=data),
        ):
            x.secondary(90, root)
        stats = x.pd.read_csv(root / "90_1.csv")
        np.testing.assert_allclose(
            stats.query("metric=='RMS'")["mean"], np.pi / 2
        )
        eq(stats.query("metric=='loss'")["mean"].values, 0.0)
        eq(np.load(root / "90_1.npz")["Q"][:, 0, :, 0, :], 0.25)

    def test_frame_paths(self):
        from unittest.mock import patch

        with patch.object(x.b, "load_base", return_value="survey"):
            self.assertEqual(x.baseline(60), "survey")
        self.assertEqual(x.tangent_file(90).name, "tangent90.h5")

    def test_resume_order(self):
        from unittest.mock import Mock, call, patch

        workflow = Mock()
        with patch.multiple(
            x, tangent=workflow.tangent, ordinary=workflow.ordinary
        ):
            x.main("resume")
            self.assertEqual(
                workflow.mock_calls, [call.tangent(True), call.ordinary(True)]
            )
            with self.assertRaises(ValueError):
                x.main("invalid")


if __name__ == "__main__":
    unittest.main()
