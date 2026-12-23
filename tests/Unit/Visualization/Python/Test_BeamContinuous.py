# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamContinuous as c


class TestBeamContinuous(unittest.TestCase):
    def test_prepare_and_analyze(self):
        from types import SimpleNamespace
        from unittest.mock import Mock, patch

        import pandas as pd
        from matplotlib.figure import Figure

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = (dict(Cohort=dict(Parents=[0])), None, None, None)
            image = SimpleNamespace(pixel_solid_angle=np.array([[2.0]]))
            frame = Mock()

            def constant(parent, x, base):
                return dict(values=np.ones((len(x), 4, 3)))

            frame.evaluate.side_effect = constant
            with (
                patch.object(c, "ROOT", root),
                patch.object(c, "METHODS", [None]),
                patch.object(c, "LEVELS", [(1, 2)]),
                patch.object(c.r, "render_production", return_value=image),
                patch.object(
                    c.r,
                    "frame_index",
                    return_value=SimpleNamespace(mask_code=np.array([0])),
                ),
                patch.object(
                    c.r, "union_frame", return_value="baseline"
                ) as union,
                patch.object(c, "Search", return_value=frame),
                patch.object(c, "verify"),
                patch.object(c, "definition", return_value=dict(version=1)),
            ):
                c.prepare(inputs)
                union.assert_called_once_with(None, None, [], np.array([0]))
                with np.load(root / "offline.npz") as saved:
                    np.testing.assert_equal(saved["parents"], [0])
                    np.testing.assert_equal(saved["area"], [2])
                    np.testing.assert_equal(saved["det"], 2.0)
                    np.testing.assert_equal(saved["banks"], 2.0)
                image.pixel_solid_angle[0, 0] = 3
                with (
                    patch.object(c, "checked"),
                    self.assertRaises(AssertionError),
                ):
                    c.analyze(inputs)
                self.assertFalse((root / "results").exists())
            data = pd.DataFrame(
                [
                    dict(
                        method=c.name(method),
                        n=n,
                        group="all",
                        j=j,
                        weight="raw",
                        sky="texture",
                        Gcv=-1.0e-12,
                        gain=0.5,
                    )
                    for method in c.METHODS
                    for n in (8, 16, 32)
                    for j in range(8)
                ]
            )
            with patch.object(Figure, "savefig", autospec=True) as save:
                c.plots(root, data, data)
                self.assertEqual(
                    [x.args[1].name for x in save.call_args_list],
                    ["resolution.png", "cost.png"],
                )
                np.testing.assert_allclose(
                    np.asarray(
                        save.call_args.args[0].axes[0].lines[1].get_ydata(),
                        float,
                    ),
                    -1.0,
                )
            with (
                patch.object(c.phase, "phase_zero"),
                patch.object(
                    c.phase, "manifest", return_value=dict(digest="stale")
                ),
                self.assertRaises(AssertionError),
            ):
                c.verify(inputs)

    def test_protocol(self):
        import json
        from types import SimpleNamespace
        from unittest.mock import patch

        plan = dict(
            Cohort=dict(Parents=[5]),
            Arms={a: dict(Launches=[]) for a in ("M-risk", "E-risk")},
            Inputs=dict(BeamSettings={}),
        )
        req = SimpleNamespace(
            ray_key="synthetic",
            cache_key="key",
            ray_fingerprint=c.v._sha256("synthetic"),
            request_digest="req",
        )
        inputs = (plan, req, None, None)
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(c, "ROOT", Path(tmp)),
            patch.object(c, "STAGES", (1,)),
            patch.object(c, "CAP", 16),
            patch.object(c.phase, "load", return_value=inputs),
        ):
            m = c.definition(plan, req)
            self.assertEqual(
                [(x["parent"], x["j"], x["count"]) for x in m["chunks"]],
                [(5, i, 2) for i in range(8)],
            )
            file = Path(tmp) / "offline.npz"
            file.write_bytes(b"known")
            m["offlineSHA"] = c.v._file_sha256(file)
            m["digest"] = c.r._sha256_json(m)
            (Path(tmp) / "protocol.json").write_text(json.dumps(m))
            fake = FakeReferenceTracer()
            with patch.object(c.phase, "acquire", return_value=fake) as get:
                c.main("trace")
                self.assertEqual(fake.num_rays, 16)
                get.assert_called_once_with(req)
                from unittest.mock import Mock

                frame = Mock()
                frame.evaluate.return_value = dict(
                    code=np.ones(2, int),
                    direction=np.zeros((2, 3)),
                    values=np.zeros((2, 4, 3)),
                    dist=np.ones(2),
                    extent=np.zeros(2),
                )
                q, ref, node, measures, angles, flags = c.stage_nodes(
                    m, 1, [5], [2.0], [frame]
                )
                np.testing.assert_equal(q, 0)
                np.testing.assert_equal(ref[:, 0, 0, 0], 2)
                np.testing.assert_allclose(node[:, 0, 0, 0], 2 * np.sqrt(3))
                np.testing.assert_equal(measures["falseCapture"], 1)
                self.assertTrue(np.isnan(angles).all())
                self.assertEqual(flags, [])
                c.main("resume")
                self.assertEqual(fake.num_rays, 16)
                file.write_bytes(b"stale")
                with self.assertRaises(AssertionError):
                    c.checked(inputs)
            self.assertFalse(list(Path(tmp).glob("*.partial")))

    def test_tables(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import pandas as pd

        method = ("M-risk", 2)
        self.assertEqual(c.name(method), "M-risk/2")
        parents = np.array([7, 9])
        plan = {"Arms": {"M-risk": dict(Targets=[7])}}
        with (
            patch.object(c, "METHODS", [None, method]),
            patch.object(c, "SKIES", ["white"]),
            tempfile.TemporaryDirectory() as tmp,
        ):
            banks = np.zeros((2, 8, 2, 2, 1, 3))
            banks[:, :, :, 0, 0, 0] = 3
            banks[:, :, :, 1, 0, 0] = 2
            det = banks[0, :4].copy()
            det[1, 0, 0, 0, 0] = 5
            archive = dict(banks=banks, det=det, parents=parents)
            c.convergence(Path(tmp), archive)
            df = pd.read_csv(Path(tmp) / "convergence.csv")
            first = df.iloc[0]
            self.assertEqual(
                (first.parent, first.red, first.phaseChange), ("all", 6, 2)
            )
            self.assertAlmostEqual(first.norm, np.sqrt(18))
            q = banks[0]
            ref = np.zeros_like(q[:, :, :1])
            ref[..., 0] = 1
            _, summary, control = c.photo_rows(
                plan,
                parents,
                32,
                archive,
                q,
                ref,
                np.linalg.norm(q - ref, axis=-1),
            )
            np.testing.assert_equal(control, ref)
            selected = next(
                x
                for x in summary
                if x["method"] == "M-risk/2"
                and x["group"] == "selected"
                and x["weight"] == "raw"
            )
            self.assertEqual(
                [
                    selected[k]
                    for k in (
                        "Gdirect",
                        "Gcv",
                        "UGain",
                        "GcvPerLaunch",
                        "fluxVarCV",
                    )
                ],
                [3, 3, 3, 1.5, 0],
            )
            keys = (
                "gain unknown H newSq oldSq joint worse closer high highBetter"
                " highWorse known H0 falseSky falseCapture"
            )
            m = {k: np.zeros((8, 2, 2)) for k in keys.split()}
            for k in ("joint", "known", "oldSq"):
                m[k][:] = 1
            m["newSq"][:] = 4
            rows = c.geometry_rows(
                plan, 1, parents, m, np.full((8, 2, 2, 2), 2.0)
            )
            self.assertEqual(
                (rows[8]["rms"], rows[8]["p95"], rows[8]["nodesPerParent"]),
                (2, 2, 16),
            )
        y = dict(
            code=np.array([0, 1]),
            direction=np.array([[1.0, 0, 0], [0.0, 1, 0]]),
        )
        np.testing.assert_equal(
            c.angle(y, np.array([0, 0]), np.array([[0.0, 1, 0], [0.0, 1, 0]])),
            [np.pi / 2, np.nan],
        )
        np.testing.assert_equal(
            c.intensity(y["code"], y["direction"])[:, 0], [[1, 1, 1], [0, 0, 0]]
        )
        data = pd.DataFrame(
            [
                dict(
                    method=arm + "/66",
                    group="all",
                    weight="raw",
                    j=j,
                    sky="texture",
                    n=n,
                    Gcv=-2.0,
                    gain=1.0,
                    unknown=0,
                )
                for arm in ("M-risk", "E-risk")
                for n in (16, 32)
                for j in range(8)
            ]
        )
        self.assertEqual(
            c.primary(data, data).status.tolist(),
            ["deterioration", "improvement"] * 2,
        )
        frame = SimpleNamespace(
            index=SimpleNamespace(
                column=[0, 1],
                line=[0, 0],
                rows=dict(
                    PixelOffset=np.zeros((2, 2)),
                    RayIndex=np.arange(2),
                    SampleId=np.zeros(2, int),
                ),
            )
        )
        search = c.Search(frame)
        direction = np.tile([1.0, 0.0, 0.0], (2, 1))
        oracle = SimpleNamespace(
            owner_row=np.array([[0, 1]]),
            distance2=np.array([[0.25, 0.0625]]),
            direction=direction[None],
            outcome=np.array([[0, 1]]),
        )
        with (
            patch.object(
                c.r,
                "predict_nodes",
                return_value=(np.array([0, 1]), None, np.zeros(2), direction),
            ),
            patch.object(c.r, "union_nearest", return_value=(oracle, None)),
        ):
            values = c.evaluate(
                0, np.array([[0.5, 0], [0.75, 0]]), [0.25, 0.75], [search]
            )
            np.testing.assert_equal(values[0, 0], [0.25] * 3)

    def test_paired_pseudovalues(self):
        # The two methods share each realization. Enumerate ordered pairs
        # after deleting the same draw for both methods.
        x = np.array(
            [
                [[1.0, 2.0], [1.0, 0.0]],
                [[0.0, -1.0], [3.0, 1.0]],
                [[2.0, 1.0], [-2.0, 2.0]],
                [[0.0, 3.0], [2.0, -3.0]],
            ]
        )

        def contrast(y):
            return c.cross(y)[0] - c.cross(y)[1]

        def oracle(ids):
            return sum(
                x[i, 0] @ x[j, 0] - x[i, 1] @ x[j, 1]
                for i in ids
                for j in ids
                if i != j
            ) / (len(ids) * (len(ids) - 1))

        expected = oracle(range(4))
        pseudo = [
            4 * expected - 3 * oracle([j for j in range(4) if j != i])
            for i in range(4)
        ]
        self.assertAlmostEqual(contrast(x), expected)
        self.assertAlmostEqual(
            c.jackknife(x, contrast), np.std(pseudo, ddof=1) / 2
        )
        self.assertNotEqual(contrast(x), contrast(x[:3]))
        # Independent banks are asymmetric. Q shares offsets with R.
        a = np.array([5.0, 1.0]).reshape(1, 1, 2, 1, 1)
        direct, control, ref = c.gains(
            a, a + 2, a - 1, np.full((1, 1, 1, 1, 1), 2.0)
        )
        self.assertEqual(ref.item(), 5.0)
        self.assertEqual(direct[0, 0, 1].item(), 24.0)
        self.assertEqual(control[0, 0, 1].item(), 0.0)

    def test_filter(self):
        with c.d.offline():
            u = (np.arange(100000) + 0.5) / 100000
            x = c.transform(u, u)
            r2 = (x * x).sum(1)
            c.close(np.expm1(-r2) / np.expm1(-4), u)
            self.assertAlmostEqual(r2.mean(), 1 - 4 / np.expm1(4))
            xy, w = c.grid(32, 64, 0.5)
            self.assertAlmostEqual(w.sum(), 1)
            x = c.sample("reference", 8, 2, 13)
            c.equal(c.phase.launches([13], x)[:, 1:], x)
            sky = x[:, 0] > 0
            code = np.where(sky, c.v.SKY, c.v.CAPTURED_OUTCOME)
            direction = np.tile([1.0, 0.0, 0.0], (len(x), 1))
            white = c.intensity(code, direction)[:, c.SKIES.index("white")]
            c.close(white.mean(0), 0.5)
            masks = c.d.visibility(
                np.ones(3), np.array([0, 0, -1]), np.array([0, 1, 1])
            )
            self.assertTrue(masks["lost"][2])
            c.equal(masks["corrected"].sum() - masks["newWrong"].sum(), 0)

    def test_streams(self):
        with ThreadPoolExecutor(2) as pool:
            xs = list(pool.map(lambda s: c.sample(s, 8, 0, 7), c.STREAMS))
        self.assertEqual(len(set(x.tobytes() for x in xs)), 3)
        for s, x in zip(c.STREAMS, xs):
            c.equal(x, np.concatenate(np.array_split(c.sample(s, 8, 0, 7), 3)))
        fp = c.v._sha256("fixture")
        m = dict(digest="test", fingerprint=fp, rayKey="fixture")
        chunk = dict(
            id=0,
            entry=0,
            start=0,
            count=128,
            n=8,
            j=0,
            parent=7,
            digest=c.v.launch_digest(c.phase.launches([7], xs[2]), fp),
        )
        for chunks in [[chunk, chunk], [dict(chunk, count=c.CAP + 1)]]:
            with self.assertRaises(ValueError):
                c.enforce(chunks, c.CAP)
        with c.d.offline(), tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def run(manifest):
                return c.phase.run_chunk(
                    root,
                    c.ticket(manifest, chunk),
                    chunk,
                    c.v.ReferenceLookup(fp),
                    FakeReferenceTracer,
                )

            self.assertEqual(run(m), 128)
            self.assertEqual(run(m), 0)
            with self.assertRaises(AssertionError):
                run(dict(m, digest="stale"))
            c.phase.path(root, chunk).unlink()
            with self.assertRaises(ValueError):
                run(m)

    def test_statistics(self):
        a = np.broadcast_to(
            np.array([2.0, 1.0])[None, None, :, None, None], (8, 1, 2, 1, 1)
        )
        ref = np.arange(-3.5, 4)[:, None, None, None, None]
        for q, useful in [(a + ref, True), (a - ref, False)]:
            direct, cv, y = c.gains(a, a, q, ref)
            self.assertEqual(cv[:, 0, 1].mean(), 3)
            self.assertEqual(cv.var() < direct.var(), useful)
            self.assertEqual(y.var() < ref.var(), useful)
        c.equal(c.cross(a), a[0, ..., 0] ** 2)
        self.assertLess(c.cross(ref).item(), 0)
        x = ref.ravel()
        s = c.interval(x)
        self.assertAlmostEqual(s["hi"], 2.36462425 * s["se"])
        self.assertAlmostEqual(c.jackknife(x, np.mean), s["se"])
        self.assertTrue(np.isnan(c.ratio(2, 0)))
        self.assertEqual(c.decision(x, 1)["status"], "inconclusive")
        self.assertEqual(
            c.decision(x + 10, 10, [-1])["status"], "integration sensitive"
        )
        self.assertEqual(
            c.decision(x - 10, 1)["status"], "integration sensitive"
        )
        self.assertTrue(c.decision(x + 10, 10)["resolved"])
        self.assertFalse(c.decision(x + 10, 6)["resolved"])
        self.assertEqual(
            c.decision(x + 10, 10, complete=False)["status"], "unresolved"
        )

    def test_loss_and_support(self):
        # Weighted distinct pairs, checked against the explicit double sum.
        errors = np.random.default_rng(35).normal(size=(8, 2, 3, 4, 3))
        w = np.array([1.0, 0.5])
        expected = (
            sum(
                (errors[j] * errors[k]).sum(-1)
                for j in range(8)
                for k in range(8)
                if j != k
            )
            / 56
        )
        c.close(c.cross(errors), expected)
        c.close(c.losses(errors, w)[:3], np.einsum("p,pmk->mk", w, expected))
        missing = c.summarize_loss(np.zeros_like(errors), w)
        self.assertTrue(missing["relativeL2Unstable"].all())
        self.assertTrue(np.isnan(missing["benefit"]).all())
        self.assertEqual(c.decision(np.ones(8), 1)["status"], "improvement")
        self.assertEqual(c.decision(-np.ones(8), -1)["status"], "deterioration")
        err = np.array([c.v.SKY, c.v.CAPTURED_OUTCOME])
        base = dict(dist=np.ones(2), code=err, extent=np.zeros(2))
        new = dict(dist=np.zeros(2), code=err[::-1])
        angles = np.full(2, np.nan)
        flags = c.indicators(base, new, np.full(2, c.v.SKY), angles, angles)
        c.equal(flags["gain"], [-1, 1])
        with c.d.offline(), self.assertRaises(AssertionError):
            c.d.rt.initialize()

    def test_method_isolation(self):
        keys = [[i, 0] for i in range(27)]
        plan = dict(
            LaunchColumns=[
                "I",
                "J",
                "RayIndex",
                "SampleId",
                "OffsetRight",
                "OffsetDown",
                "Level",
                "Group",
            ],
            Launches=[[i, 0, 0, i, i / 6, 0, 26, 0] for i in range(27)],
            Arms={
                "M-risk": {"Launches": keys[:26]},
                "E-risk": {"Launches": keys[1:]},
            },
        )
        c.equal(c.phase.prefix(plan, "M-risk", 26), np.arange(26))
        c.equal(c.phase.prefix(plan, "E-risk", 26), np.arange(1, 27))
        with self.assertRaises(ValueError):
            c.phase.prefix(plan, "E-risk", 104)


if __name__ == "__main__":
    unittest.main()
