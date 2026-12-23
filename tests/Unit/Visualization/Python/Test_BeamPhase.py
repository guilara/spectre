# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import numpy.testing as npt
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamPhase as p


class TestBeamPhase(unittest.TestCase):
    def test_phase_export(self):
        import json
        from unittest.mock import patch

        import pandas as pd
        from matplotlib.figure import Figure

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(p, "ROOT", Path(tmp)),
            patch.object(p.d, "ROOT", Path(tmp)),
            patch.object(p.sys, "argv", ["study", "analyze", "results"]),
        ):
            root = Path(tmp)
            method = ("M-risk", 66)
            parents = np.arange(27)
            z = np.zeros((27, 2), int)
            states = {}
            for phase in (0.0, 0.5):
                states[1, phase] = {}
                for key in (None, method, "ref"):
                    code = z.copy()
                    if (phase == 0 and key is None) or (
                        phase == 0.5 and key == method
                    ):
                        code[0, 0] = 1
                    state = p.samples(
                        code, np.broadcast_to([1.0, 0.0, 0.0], (27, 2, 3))
                    )
                    state.update(
                        ray=z + int(key == method),
                        sample=z,
                        dist=z + int(key is None),
                        xy=np.zeros((27, 2, 2)),
                        extent=z,
                    )
                    states[1, phase][key] = state
            plan = dict(
                Arms={
                    arm: dict(Targets=[0], Launches=[[i, 0] for i in range(66)])
                    for arm in ("M-risk", "E-risk")
                }
            )
            levels = {}
            for key, loss in [("nominal:0", 0.5), ("common:104", 0.0)]:
                levels[key] = dict(
                    Groups=dict(
                        All=dict(
                            Visibility=dict(Total=loss),
                            Flux={
                                "texture": dict(RelativeL2=loss / np.sqrt(27))
                            },
                        )
                    )
                )
            data = {
                "Quadratures": {
                    "1x2": {
                        "Variants": {
                            p.r.CONSERVATIVE: {"Arms": {"M-risk": levels}}
                        }
                    }
                }
            }
            (root / "C_full_summary.json").write_text(json.dumps(data))
            with (
                patch.object(
                    p,
                    "reconstruct",
                    return_value=(
                        states,
                        parents,
                        np.ones(27),
                        np.ones(27, bool),
                    ),
                ),
                patch.object(p, "METHODS", [method]),
                patch.object(p, "POOLS", {1: {"full": [0.0, 0.5]}}),
                patch.object(p.r, "SKIES", {"texture": p.v.white_sky}),
                patch.object(Figure, "savefig", autospec=True) as save,
            ):
                p.analyze((plan,), dict(digest="fixture"))
                self.assertEqual(
                    save.call_args_list[0].args[1], root / "results/gains.png"
                )
                self.assertEqual(
                    save.call_args_list[0].args[0].axes[0].get_title(),
                    "Visibility gain",
                )
                self.assertEqual(len(save.call_args_list), 5)
            out = root / "results"
            scores = pd.read_csv(out / "scores.csv").query("weighting=='raw'")
            npt.assert_allclose(scores.Gv, [0.5, -0.5, 0])
            decisions = json.loads((out / "decisions.json").read_text())
            self.assertEqual(decisions["manifest"], "fixture")
            self.assertEqual(decisions["sensitivity"][0]["reversals"], ["0.5"])

    def test_frozen_baseline(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import h5py

        import spectre.RayTracer as rt

        req = SimpleNamespace(ray_fingerprint="test", metadata={})
        image = SimpleNamespace(
            pixel_solid_angle=np.array([[np.nan]]),
            rows=dict(BeamValid=np.array([True])),
            footprints=dict(AngularJacobian=np.zeros((1, 2, 2))),
        )
        plan = dict(Screening=dict(Selected=dict(M=[3], E=[9])))

        def score(plan, req, beams, study, refs, *args, **kwargs):
            rule = p.r.RULES["M"]
            found = p.calibration.parent_selection(
                rule, SimpleNamespace(parents=np.array([9, 3])), {}
            )
            npt.assert_equal(found, [False, True])
            self.assertEqual(refs(), "known")
            return {}, {}, [dict(count=2)], {}

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(p.d, "ROOT", Path(tmp)),
            patch.object(
                p.v, "read_reference_files", return_value="known"
            ) as read,
            patch.object(p.r, "score_repair", side_effect=score),
            patch.object(p.r, "render_production", return_value=image),
        ):
            root = Path(tmp)
            (root / "C_full_summary.json").write_text("{}")
            (root / "C_full_parents.json").write_text("{}")
            (root / "C_full_arms.csv").write_text("count\n2\n")
            with h5py.File(root / "C_full_nodes.h5", "w") as file:
                file.attrs["PlanDigest"] = p.d.DIGEST
            self.assertEqual(p.phase_zero(plan, req, None, None), "known")
            read.assert_called_with(["out/validation5b/C_rays"], "test")
            with (
                patch.object(p, "merged"),
                patch.object(
                    p.r,
                    "frame_index",
                    return_value=SimpleNamespace(mask_code=np.array([0])),
                ),
                patch.object(p.v, "render_production", return_value=image),
                self.assertRaises(AssertionError),
            ):
                p.reconstruct(
                    (plan, req, None, None), dict(chunks=[], parents=[0])
                )
        with (
            patch.object(rt, "initialize") as init,
            patch.object(rt, "KerrSchild"),
            patch.object(p, "replace") as cam,
            patch.object(p.v, "ReferenceRayTracer") as tracer,
            patch.object(p.v, "check_live_configuration") as check,
        ):
            self.assertIs(p.acquire(req), tracer.return_value)
            init.assert_called_once_with(num_threads=6)
            cam.return_value.make_camera.assert_called_once_with(
                integration_time=500.0
            )
            check.assert_called_once_with(
                req, tracer.return_value.metadata.return_value
            )

    def test_stage_restart(self):
        import json
        from types import SimpleNamespace
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            req = SimpleNamespace(
                ray_key="test",
                ray_fingerprint=p.v._sha256("test"),
                cache_key="camera",
                request_digest="req",
                resolution=(128, 96),
                parents=np.r_[np.arange(27), 3381],
            )
            beams = SimpleNamespace(
                arrays=dict(
                    RayIndex=np.array([0]), PixelOffset=np.zeros((1, 2))
                )
            )
            plan = dict(
                Cohort=dict(Parents=list(range(27))),
                Inputs=dict(BeamSettings={}),
            )
            inputs = (plan, req, beams, beams)
            with (
                patch.object(
                    p,
                    "STAGES",
                    [(1, s, i + 1) for i, s in enumerate([0, 0.25, 0.5])],
                ),
                patch.object(p, "BUDGET", 162),
            ):
                m = p.manifest(*inputs)
                launch = p.rotate(1, 0)[0][0]
                beams.arrays["PixelOffset"][0] = launch
                changed = p.manifest(*inputs)
                self.assertIn(
                    launch.tolist(), changed["entries"][0]["anchorHits"]
                )
                beams.arrays["PixelOffset"][:] = 0
            self.assertEqual([x["count"] for x in m["chunks"]], [54] * 3)
            self.assertEqual(m["entries"][0]["anchorHits"], [])
            fake = FakeReferenceTracer()
            original = p.v.read_reference_files
            with (
                patch.object(p.v, "read_reference_files") as read,
                patch.object(p, "acquire", return_value=fake) as get,
            ):

                def cache(files, fp):
                    if files == ["out/validation5b/C_rays"]:
                        return p.v.ReferenceLookup(fp)
                    return original(files, fp)

                read.side_effect = cache
                p.execute(root, m, req, False)
                get.assert_called_once_with(req)
                self.assertEqual(fake.num_rays, 162)
                with self.assertRaisesRegex(ValueError, "resume"):
                    p.execute(root, m, req, False)
                p.execute(root, m, req, True)
                self.assertEqual(fake.num_rays, 162)
            with (
                patch.object(p, "ROOT", root),
                patch.object(p, "load", return_value=inputs),
                patch.object(p, "manifest", return_value=m),
                patch.object(p, "execute") as run,
            ):
                (root / "manifest.json").write_text(json.dumps(m))
                p.main("resume")
                run.assert_called_once_with(root, m, req, True)
                (root / "manifest.json").write_text("{}")
                with self.assertRaises(AssertionError):
                    p.main("trace")
                self.assertEqual(run.call_count, 1)
        with (
            patch.object(
                p.r, "read_plan", return_value={"PlanDigest": "stale"}
            ),
            self.assertRaises(AssertionError),
        ):
            p.load()

    def test_flux_pool(self):
        method = ("M", 1)
        plan = {"Arms": {"M": dict(Targets=[0], Launches=[[0, 0]])}}
        parents = np.arange(27)
        complete = np.ones(27, bool)
        area = np.ones(27)
        area[0] = 2.0
        z = np.zeros((27, 2), int)
        states = {}
        for phase in (0, 0.5):
            states[1, phase] = {}
            for key in (None, method, "ref"):
                code = z.copy()
                if phase == 0 and key is None:
                    code[0, 0] = 1
                state = p.samples(
                    code, np.broadcast_to([1.0, 0.0, 0.0], (27, 2, 3))
                )
                state.update(
                    ray=z + int(key == method),
                    sample=z,
                    dist=z + int(key is None),
                    xy=np.zeros((27, 2, 2)),
                    extent=z,
                )
                states[1, phase][key] = state
                if key == method:
                    state["direction"] = np.broadcast_to(
                        [0.0, 1.0, 0.0], (27, 2, 3)
                    )
        rows, table, launches, _ = p.measure(
            plan, 1, "both", [0, 0.5], method, states, parents, area, complete
        )
        self.assertAlmostEqual(rows[0]["ARMS"], np.pi / 2)
        self.assertEqual(rows[0]["BRMS"], 0)
        self.assertEqual(rows[0]["Gv"], 0.25)
        self.assertEqual(launches.net.item(), 0.25)
        self.assertEqual(launches.wins.item(), 108)
        self.assertEqual(table.whiteB0.iloc[0], 1.5)
        self.assertAlmostEqual(rows[0]["whiteBNum"], 0.75)
        self.assertAlmostEqual(rows[0]["whiteGain"], 0.25 / 30)
        complete[0] = False
        rows, table, _, _ = p.measure(
            plan, 1, "both", [0, 0.5], method, states, parents, area, complete
        )
        self.assertTrue(np.isnan(table.whiteB0.iloc[0]))
        self.assertEqual(rows[0]["whiteBNum"], 0)
        self.assertEqual(rows[0]["tSign"], 0)

    def test_phase_mass(self):
        weights = p.normalized([np.array([1.0, 3.0]), np.array([90.0, 10.0])])
        npt.assert_allclose(weights, [0.125, 0.375, 0.45, 0.05])
        # Repeated nodes remain in the pooled quadrature.
        pooled = p.pool([np.array([[1.0, 2.0]]), np.array([[1.0, -1.0]])])
        self.assertAlmostEqual((pooled @ weights)[0], 1.275)
        nodes, _ = p.rotate(1, 0.5)
        npt.assert_allclose(
            nodes, [[-np.sqrt(2), 0], [np.sqrt(2), 0]], atol=1.0e-15
        )

    def test_rotation(self):
        with p.d.offline():
            for n in (8, 16):
                x, w = p.rotate(n, 0)
                base = p.r.quadrature_nodes(n, 2 * n, 2.0)
                npt.assert_equal(x, base[0])
                npt.assert_equal(w, base[1])
                for s in (0.25, 0.5, 0.75):
                    y, v = p.rotate(n, s)
                    npt.assert_allclose(
                        np.linalg.norm(y, axis=1), np.linalg.norm(x, axis=1)
                    )
                    npt.assert_equal(w, v)
                    self.assertAlmostEqual(
                        np.arctan2(*y[0, ::-1]), (0.5 + s) * np.pi / n
                    )
                    table = p.launches([3, 7], y)
                    npt.assert_equal(table[len(y) :, 1:], y)
                    npt.assert_equal(table[len(y) :, 0], 7)
                record = p.interleave(n, [0, 0.5])
                self.assertEqual(record["azimuth"], 4 * n)
                self.assertAlmostEqual(record["freshOrigin"], np.pi / (4 * n))
                p.interleave(n, [0, 0.25, 0.5, 0.75])
                self.assertAlmostEqual(p.normalized([w, w, w]).sum(), 1.0)
                self.assertEqual(p.sign(1e-12), 0)
                self.assertEqual(p.sign(-2e-12), -1)
                # The first node moves across a sharp edge at 0.3 radians.
                for s, expected in [(0, 1), (0.5, -1)]:
                    first = p.rotate(8, s)[0][0]
                    ref = np.array([int(np.arctan2(*first[::-1]) < 0.3)])
                    result = p.d.visibility(np.zeros(1), np.ones(1), ref)
                    self.assertEqual(
                        int(result["corrected"][0])
                        - int(result["newWrong"][0]),
                        expected,
                    )
                npt.assert_equal(
                    p.r.mirror_weights(
                        np.array([0, 2, 1]), np.ones(3, bool), (2, 2)
                    ),
                    [0.5, 0.5, 1],
                )
                self.assertTrue(
                    p.d.visibility(
                        np.array([1]), np.array([-1]), np.array([0])
                    )["lost"][0]
                )
                with self.assertRaises(ValueError):
                    p.prefix({}, "E-risk", 104)

    def test_prefix_isolation(self):
        keys = [[i, 0] for i in range(27)]
        plan = {
            "LaunchColumns": [
                "I",
                "J",
                "RayIndex",
                "SampleId",
                "OffsetRight",
                "OffsetDown",
                "Level",
                "Group",
            ],
            "Launches": [[i, 0, 0, i, i / 6, 0, 26, 0] for i in range(27)],
            "Arms": {
                "M-risk": {"Launches": keys[:26]},
                "E-risk": {"Launches": keys[1:]},
            },
        }
        with p.d.offline():
            npt.assert_equal(p.prefix(plan, "M-risk", 26), np.arange(26))
            npt.assert_equal(p.prefix(plan, "E-risk", 26), np.arange(1, 27))

    def test_pool(self):
        mass = p.normalized([np.ones(1), np.ones(1)])[None, :]
        x = np.ones((1, 1, 3))
        e, t, l = p.d.flux(p.pool([x, -x]), mass)
        self.assertEqual(l.item(), 0.0)
        self.assertGreater(t.item(), 0.0)
        npt.assert_allclose(p.d.flux(p.pool([x, x]), mass)[0], x[:, 0])

    def test_cache(self):
        with p.d.offline(), tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            key = "fixture"
            fp = p.v._sha256(key)
            m = dict(
                digest="study",
                parents=[1],
                entries=[],
                fingerprint=fp,
                rayKey=key,
            )
            cache = p.v.ReferenceLookup(fp)
            chunks = []
            for i, s in enumerate((0.25, 0.5)):
                x = p.rotate(8, s)[0][:3]
                m["entries"].append(dict(offsets=x))
                chunks.append(
                    dict(
                        id=i,
                        entry=i,
                        start=0,
                        count=3,
                        digest=p.v.launch_digest(p.launches([1], x), fp),
                    )
                )

            def work(c):
                return p.run_chunk(root, m, c, cache, FakeReferenceTracer)

            with ThreadPoolExecutor(2) as pool:
                self.assertEqual(list(pool.map(work, chunks)), [3, 3])
            lookup = p.merged(root, m, chunks[::-1])
            serial = root / "serial"
            serial.mkdir()
            for c in chunks:
                self.assertEqual(work(c), 0)
                p.run_chunk(serial, m, c, cache, FakeReferenceTracer)
                x = p.table(m, c)
                found, actual = lookup.get(x)
                self.assertTrue(found.all())
                expected = p.validate(p.path(serial, c), m, c)
                for k in actual:
                    npt.assert_equal(actual[k], expected[k])
            with self.assertRaises(AssertionError):
                p.validate(p.path(root, chunks[0]), m, chunks[1])
            with self.assertRaises(AssertionError):
                p.merged(root, m, chunks + chunks)
            with self.assertRaises(AssertionError):
                p.run_chunk(
                    root,
                    dict(m, digest="stale"),
                    chunks[0],
                    cache,
                    FakeReferenceTracer,
                )
            with self.assertRaises(FileNotFoundError):
                p.merged(root / "missing", m, chunks)
            interrupted = root / "interrupted"
            interrupted.mkdir()
            p.path(interrupted, chunks[0]).with_suffix(".reserved").write_text(
                "study"
            )
            with self.assertRaises(ValueError):
                p.run_chunk(
                    interrupted, m, chunks[0], cache, FakeReferenceTracer
                )


if __name__ == "__main__":
    unittest.main()
