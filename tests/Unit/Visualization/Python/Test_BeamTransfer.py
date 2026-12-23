# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose, assert_equal

from spectre.Visualization import BeamTransfer as b


class TestTransfer(unittest.TestCase):
    def test_reconstruction(self):
        import json
        from unittest.mock import Mock, patch

        import pandas as pd

        plan = dict(
            costs=[1],
            keys=[[600, 0]],
            identities=[[100, 2, 0, 0]],
            arms={arm: dict(order=[[600, 0]]) for arm in "EMU"},
        )
        sample = dict(parents=[1], chunks=list(range(8)), digest="synthetic")
        pop = dict(
            mask=np.array([0, 0]), area=np.array([2.0]), parent=np.array([1])
        )
        fake = Mock()

        def evaluate(parent, x):
            z = np.zeros(len(x))
            return dict(
                values=np.ones((len(x), 4, 3)),
                ray=z + parent,
                sid=z,
                code=z.astype(int),
                direction=np.tile([1.0, 0, 0], (len(x), 1)),
                extent=z,
                dist=z,
            )

        fake.evaluate.side_effect = evaluate
        from Test_BeamValidation import FakeReferenceTracer

        result = FakeReferenceTracer(overrides={1: (1, True)}).trace(
            np.array([1]), np.zeros((1, 2))
        )
        result["Launches"] = np.array([[1.0, 0, 0]])
        with (
            TemporaryDirectory() as tmp,
            patch.object(b, "ROOT", Path(tmp)),
            patch.object(b, "checked", return_value=(plan, sample)),
            patch.object(b, "pop", return_value=pop),
            patch.object(b, "load_base"),
            patch.object(b, "study"),
            patch.object(b.r, "union_frame"),
            patch.object(b.c, "Search", return_value=fake),
            patch.object(b, "valid_reference", return_value=result),
            patch.object(b, "points", return_value=np.zeros((2, 2))),
            patch.object(b, "summarize") as summary,
            patch.object(b, "figures") as draw,
        ):
            b.analyze()
            out = Path(tmp) / "results"
            summary.assert_called_once_with(out, pop, plan, sample)
            draw.assert_called_once_with(out, plan)
            with np.load(out / "flux.npz") as data:
                assert_equal(data["Q"], 2)
                assert_equal(data["cv"], 0)
                assert_equal(data["R"][:, :, :, 0], 2)
            self.assertEqual(fake.evaluate.call_count, 24)
            self.assertEqual(
                json.loads((out / "incomplete.json").read_text()), []
            )
            frame = pd.read_csv(out / "nodes.csv")
            self.assertEqual(frame.query("method=='E1'").gain.tolist(), [0] * 8)
        with (
            TemporaryDirectory() as tmp,
            patch.object(b, "TANGENT", Path(tmp) / "tangents.h5"),
        ):
            b.TANGENT.write_bytes(b"sample")
            b.reserve(b.TANGENT, 1, 1, "synthetic")
            b.publish(b.TANGENT, 1, b.time.monotonic())
            with (
                patch.object(
                    b.r, "read_chunk", return_value=({"Seal": "stale"}, {}, {})
                ),
                self.assertRaises(AssertionError),
            ):
                b.study(plan, sample)
        with (
            patch.object(
                b, "load_base", return_value=SimpleNamespace(arrays={})
            ),
            patch.object(
                b.r,
                "render_production",
                return_value=SimpleNamespace(
                    footprints={"AngularJacobian": np.full((1, 2, 2), np.nan)},
                    rows={"BeamValid": np.array([True])},
                ),
            ),
            patch.object(
                b.r,
                "frame_index",
                return_value=SimpleNamespace(mask_code=np.zeros(12288)),
            ),
            patch.object(b.r, "trusted_classes"),
            patch.object(b.h.cal, "parent_footprints"),
            self.assertRaises(AssertionError),
        ):
            b.population()

    def test_scene_and_cost_guards(self):
        import json
        from unittest.mock import Mock, patch

        self.assertEqual(b.key(dict(Mass=1, SkyColor="ignored")), "Mass=1\n")
        position = [np.hypot(50, 0.5) * np.sqrt(3) / 2, 0, 25]
        metadata = {"CameraPosition" + k: x for k, x in zip("XYZ", position)}
        for axis in ("FourVelocity", "Forward", "Up", "Right"):
            for k in "TXYZ":
                metadata["Camera" + axis + k] = 0.0
        with self.assertRaises(AssertionError):
            b.orientation(metadata, 60)
        del metadata["CameraPositionY"]
        with self.assertRaisesRegex(KeyError, "CameraPositionY"):
            b.orientation(metadata, 60)
        ref = Mock(options={}, stencil={})
        ref.metadata.return_value = {"Mass": 1}
        beam = Mock()
        beam.metadata.return_value = {"Mass": 1}
        with (
            patch.object(b, "rt") as rt,
            patch.object(b, "camera") as camera,
            patch.object(b.v, "ReferenceRayTracer", return_value=ref),
            patch.object(b.f, "AnalyticBeamTracer", return_value=beam),
            patch.object(
                b, "scene", return_value=dict(cacheKey="Mass=1\n", metadata={})
            ),
        ):
            rt.num_threads.return_value = 6
            self.assertEqual(b.acquire(), (beam, ref))
            camera.assert_called_once_with(60)
            camera.return_value.make_camera.assert_called_once_with(
                integration_time=500.0
            )
            rt.KerrSchild.assert_called_once_with(
                mass=1.0, spin=[0.0, 0.0, 0.5]
            )
            beam.metadata.return_value = {"Mass": 2}
            with self.assertRaises(AssertionError):
                b.acquire()
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "protocol.json").write_text(
                json.dumps(dict(settings=dict(CacheKey="one")))
            )
            (root / "C_plan.json").write_text(
                json.dumps(dict(Inputs=dict(CacheKey="two")))
            )
            with (
                patch.object(b.c, "ROOT", root),
                patch.object(b.c.d, "ROOT", root),
                self.assertRaises(AssertionError),
            ):
                b.main("scene")
            center = root / "center.h5"
            center.write_bytes(b"existing")
            with (
                patch.object(b, "CENTERS", center),
                patch.object(b, "scene", return_value=dict(digest="sealed")),
                patch.object(b, "acquire", return_value=(beam, ref)),
            ):
                with self.assertRaisesRegex(ValueError, "No overwrite"):
                    b.main("centers")
                self.assertEqual(center.read_bytes(), b"existing")
                with self.assertRaises(AssertionError):
                    center.with_suffix(".reserved").write_text('[1,"stale"]')
                    b.load_base(False)
            duplicate = dict(
                identities=[[0, 1, 0, 0], [0, 1, 0.25, 0]],
                keys=[[0, 0], [1, 0]],
            )
            with (
                patch.object(b, "checked", return_value=(duplicate, {})),
                patch.object(b, "load_base"),
                patch.object(b, "acquire") as acquire,
                self.assertRaises(AssertionError),
            ):
                b.tangents()
            acquire.assert_not_called()
            with (
                patch.object(
                    b,
                    "pop",
                    return_value=dict(
                        parent=np.array([0]), E=np.array([False])
                    ),
                ),
                patch.object(
                    b, "load_base", return_value=SimpleNamespace(arrays={})
                ),
                patch.object(
                    b.r, "existing_lattice_keys", return_value=([], 0)
                ),
                self.assertRaisesRegex(ValueError, "No eligible E"),
            ):
                b.plan()

    def test_population_tables(self):
        from unittest.mock import patch

        import pandas as pd
        from matplotlib.figure import Figure

        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            plan = dict(
                keys=[[0, 0]],
                costs=[1],
                arms={k: dict(order=[[0, 0]]) for k in "EMU"},
            )
            p = dict(
                parent=np.array([0, 2]),
                E=np.array([True, False]),
                M=np.array([False, True]),
                near=np.zeros(3, bool),
            )
            s = dict(
                parents=[0, 2],
                strata=[dict(Nh=2, nh=2, chosen=[0, 1], pi=1.0, code=[0, 0])],
            )
            methods = ["B", "E1", "M1", "U1"]
            rows = []
            for tag in methods:
                for parent in (0, 2):
                    for j in range(8):
                        gain = float(tag == "E1" and parent == 0)
                        rows.append(
                            dict(
                                method=tag,
                                parent=parent,
                                j=j,
                                H=1 - gain,
                                gain=gain,
                                corrected=gain,
                                newWrong=0,
                                unknown=0,
                                persistent=1 - gain,
                                fixedSky=gain,
                                fixedCapture=0,
                                wrongSky=0,
                                wrongCapture=0,
                                gainLow=gain,
                                gainHigh=gain,
                                ownSky=0.25,
                                ownSq=1,
                                pairSky=1,
                                pairSq=1,
                                pairOldSq=1,
                                skyGained=0,
                                skyLost=0,
                                closer=1,
                                worse=0,
                                high=1,
                                highBetter=1,
                                changed=gain,
                                changedVisibility=gain,
                                predictionUnknown=0,
                                joint1=1,
                                jointSq1=1,
                            )
                        )
            pd.DataFrame(rows[::-1]).to_csv(out / "nodes.csv", index=False)
            pd.DataFrame(dict(parent=[0], j=[0], changed=[128])).to_csv(
                out / "localization.csv", index=False
            )
            flux = np.zeros((8, 2, 4, 4))
            flux[:, 0, 1, :] = 0.5
            np.savez(
                out / "flux.npz", methods=methods, cv=flux, direct=flux * 2
            )
            b.summarize(out, p, plan, s)
            vis = (
                pd.read_csv(out / "visibility.csv")
                .query("method=='E1'")
                .set_index("domain")
            )
            self.assertEqual(vis.loc["all", "mean"], 0.5)
            self.assertEqual(vis.loc["E", "mean"], 1.0)
            self.assertEqual(vis.loc["M", "mean"], 0.0)
            self.assertNotIn("neither", vis.index)
            photo = pd.read_csv(out / "photometry.csv").query(
                "method=='E1' and domain=='all'"
            )
            assert_equal(photo["mean"].to_numpy(), 0.25)
            assert_equal(photo.direct.to_numpy(), 0.5)
            assert_equal(pd.read_csv(out / "geometry.csv").ownRMS.to_numpy(), 2)
            self.assertEqual(
                pd.read_csv(out / "savings.csv").fraction.item(), 0.25
            )
            with patch.object(Figure, "savefig", autospec=True) as save:
                b.figures(out, plan)
                fig, file = save.call_args.args
                self.assertEqual(file, out / "cost.png")
                assert_equal(fig.axes[0].lines[1].get_ydata(), [0, 500000])
                assert_equal(fig.axes[1].lines[1].get_ydata(), [0, 2.5e14])

    def test_sealed_sample(self):
        import json
        import time
        from unittest.mock import patch

        from Test_BeamValidation import FakeReferenceTracer

        with TemporaryDirectory() as tmp, patch.object(b, "ROOT", Path(tmp)):
            root = Path(tmp)
            scene = b.seal(root / "scene.json", dict(cacheKey="key"))
            self.assertEqual(b.scene()["cacheKey"], "key")
            with self.assertRaises(FileExistsError):
                b.seal(root / "scene.json", {})
            centers = root / "center.h5"
            other = root / "round.h5"
            for file in (centers, other):
                b.reserve(file, 2, 2, scene["digest"])
                file.write_bytes(b"ab")
                b.publish(file, 2, time.monotonic())
                self.assertEqual(
                    b.read(file.with_suffix(".receipt"))["count"], 2
                )
                b.receipt(file, 2, scene["digest"])
            archive = root / "population.npz"
            np.savez(archive, parent=[7])
            pop = b.seal(
                root / "population.json",
                dict(
                    scene=scene["digest"],
                    baseline=[b.sha(centers), b.sha(other)],
                    archive=b.sha(archive),
                ),
            )
            m = b.seal(
                root / "plan.json",
                dict(
                    population=pop["digest"],
                    keys=[[0, 0]],
                    identities=[[7, 1, 0, 0]],
                ),
            )
            beams = SimpleNamespace(
                arrays={
                    "RayIndex": np.array([7]),
                    "PixelOffset": np.zeros((1, 2)),
                }
            )
            with (
                patch.object(b, "CENTERS", centers),
                patch.object(b, "ROUND", other),
                patch.object(b, "load_base", return_value=beams),
                patch.object(b, "design", return_value=([], [7])),
                patch.object(b, "study"),
            ):
                assert_equal(b.pop()["parent"], [7])
                b.main("sample")
                plan, s = b.checked()
                self.assertEqual(plan, m)
                self.assertEqual(
                    [(ch["j"], ch["count"]) for ch in s["chunks"]],
                    [(i, 512) for i in range(8)],
                )
                fake = FakeReferenceTracer()
                with patch.object(
                    b, "acquire", return_value=(None, fake)
                ) as get:
                    b.main("references")
                    b.main("resume")
                    self.assertEqual(fake.num_rays, 4096)
                    get.assert_called_once_with()
                path = b.c.phase.path(root, s["chunks"][0])
                path.with_suffix(".reserved").write_text("stale")
                with self.assertRaises(AssertionError):
                    b.main("resume")
                archive.write_bytes(b"stale")
                with self.assertRaises(AssertionError):
                    b.pop()
            stale = dict(scene, cacheKey="other")
            (root / "scene.json").write_text(json.dumps(stale))
            with self.assertRaises(AssertionError):
                b.scene()
            with self.assertRaisesRegex(ValueError, "foreign"):
                b.dispatch("foreign")

    def test_block_covariance(self):
        # Perfectly anticorrelated neighbors cancel within each draw.
        design = dict(
            parents=[0, 1, 2],
            strata=[dict(Nh=4, nh=2, chosen=[0, 1], code=[0, 0])],
        )
        x = np.tile([0.0, 2.0], 4)
        result, records, units = b.estimate(
            design, np.stack([x, 2 - x, x * 0]), 8, details=True
        )
        self.assertEqual(result["mean"], 0.5)
        self.assertEqual(result["variance"], 0.125)
        self.assertEqual(result["conditional"], 0.0)
        self.assertEqual(records[0]["nonzero"], 1)
        self.assertEqual([u["pi"] for u in units], [0.5, 0.5])

    def test_camera(self):
        with b.c.d.offline():
            pos, direction, up, right = b.camera(60).geometry()
            assert_allclose(
                pos, [np.sqrt(2500.25) * np.sqrt(3) / 2, 0, 25], atol=1.0e-13
            )
            assert_allclose(np.cross(direction, up), right)
            self.assertGreater(up[2], 0)
            self.assertLess(abs(b.camera(90).geometry()[0][2]), 1.0e-13)

    def test_cost(self):
        grid = b.r.subdivision_grid(3)
        off = grid[np.any(grid != 0, axis=1)]
        plan = SimpleNamespace(
            batch=1,
            factor=3,
            filter_radius=2,
            num_reused=1,
            num_requests=8,
            eligible_parents=[2],
            pixel_offsets=off,
            requests=np.c_[np.full(8, 2), np.arange(1, 9), off],
        )
        self.assertEqual(b.check_round(plan), 1)
        plan.num_reused = 0
        with self.assertRaises(AssertionError):
            b.check_round(plan)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "a.h5"
            with self.assertRaises(ValueError):
                b.reserve(path, 9, 8, "60")
            b.reserve(path, 8, 8, "60")
            with self.assertRaises(FileExistsError):
                b.reserve(path, 8, 8, "60")
            with self.assertRaises(AssertionError):
                b.receipt(path, 8, "90")

    def test_placement(self):
        rng = np.random.default_rng(102)
        z = rng.normal(size=(81, 2))
        a = rng.random(81)
        d = rng.random(81)
        keys = b.r.disk_offsets()
        for weight in (a, np.full(81, 1 / 512), np.zeros(81)):
            result = b.r.greedy_placement(keys, z, weight, d, 66)
            chosen, gains = b.greedy(keys[::-1], z, weight, d)
            self.assertEqual(chosen, result.keys.tolist())
            self.assertEqual(gains, result.gains)
        tie = b.greedy(
            [[-1, 0], [1, 0]], np.zeros((1, 2)), np.ones(1), np.ones(1)
        )
        self.assertEqual(tie[0], [[-1, 0]])

    def test_blocks_and_points(self):
        ids = np.array([0, 1, 3, 128, 129, 12160])
        self.assertEqual(
            b.blocks(ids), {0: [0, 1], 1: [2], 64: [3, 4], 6080: [5]}
        )
        data = dict(
            parent=ids, E=ids == 0, M=ids == 1, visibility=np.ones((6, 512))
        )
        m = dict(keys=[[0, 0]])
        before = b.r._sha256_json(m)
        strata, sample = b.design(data, m)
        assert_equal(sample, ids.tolist())
        self.assertTrue(all(x["pi"] == 1 for x in strata))
        self.assertEqual(strata[0]["code"], (0, 0))
        self.assertEqual(b.r._sha256_json(m), before)
        a = b.points(0, 7, 3)
        self.assertEqual((a[:, 0] > 0).mean(), 0.5)
        assert_equal(a, b.points(0, 7, 3))
        self.assertFalse(np.array_equal(b.points(1, 7, 3), b.points(2, 7, 3)))
        self.assertFalse(np.array_equal(a, b.points(0, 7, 4)))
        with b.c.d.offline(), self.assertRaises(AssertionError):
            b.rt.trace_beams()

    def test_localization(self):
        base = dict(ray=np.zeros(3, int), sid=np.zeros(3, int), dist=np.ones(3))
        new = dict(
            ray=np.zeros(3, int),
            sid=np.array([1, 1, 0]),
            dist=np.array([0.0, 1.0, 1.0]),
        )
        # Addition at +1. Tied nodes may keep the center or switch.
        x = np.array([[1.0, 0.0], [0.0, 0.0], [-1.0, 0.0]])
        extra = np.array([[0.0, 1.0, 1.0, 0.0]])
        b.validate_changes(base, new, 0, x, extra)
        new["sid"][1] = 0
        b.validate_changes(base, new, 0, x, extra)
        new["sid"][2] = 1
        with self.assertRaises(AssertionError):
            b.validate_changes(base, new, 0, x, extra)
        a = np.array([0, 1, 1, 0, 0])
        z = np.array([1, 0, 1, 0, 1])
        ref = np.array([1, 1, 0, -1, -1])
        y = b.paired(a, z, ref)
        assert_equal(y["gain"], [1, -1, 0, 0, 0])
        assert_equal(y["gainLow"], [1, -1, 0, 0, -1])
        assert_equal(y["gainHigh"], [1, -1, 0, 0, 1])

    def test_design(self):
        s = dict(
            parents=[0, 1, 2, 5],
            strata=[
                dict(code=[0, 1], Nh=4, nh=2, chosen=[0, 1], pi=0.5),
                dict(code=[2, 0], Nh=1, nh=1, chosen=[2], pi=1.0),
            ],
        )
        data = np.repeat([[0.5], [0.5], [3.0], [2.0]], 8, axis=1)
        est = b.estimate(s, data, 7)
        self.assertAlmostEqual(est["mean"], 10 / 7)
        self.assertAlmostEqual(est["variance"], 8 / 49)
        self.assertEqual(est["df"], 1)
        self.assertEqual(b.classify(est, True), "inconclusive")
        self.assertEqual(b.classify(est, False), "unresolved")
        self.assertEqual(
            b.classify(b.estimate(s, data * 0, 7), True), "inconclusive"
        )
        s["strata"][1]["Nh"] = 3
        with self.assertRaises(ValueError):
            b.estimate(s, data, 7)

    def test_isolation(self):
        m = dict(
            keys=[[0, 1], [2, 3], [4, 5]],
            costs=[1],
            arms={
                a: dict(order=[k])
                for a, k in zip("EMU", [[4, 5], [2, 3], [0, 1]])
            },
        )
        self.assertEqual(
            b.prefixes(m), {"B": [], "E1": [2], "M1": [1], "U1": [0]}
        )
        ids = np.arange(400)
        p = dict(
            parent=ids, E=ids < 20, M=ids < 30, visibility=np.ones((400, 1))
        )
        first, sample = b.design(p, m)
        self.assertEqual(len(sample), 128)
        self.assertEqual(b.design(p, m)[1], sample)
        self.assertTrue(any(x["code"][0] == 4 for x in first))
        self.assertTrue(all(x["pi"] > 0 for x in first))

    def test_common_support(self):
        state = dict(
            code=np.array([b.v.SKY, b.v.CAPTURED_OUTCOME]),
            direction=np.array([[1.0, 0.0, 0.0], [np.nan] * 3]),
            ray=np.array([0, 0]),
            sid=np.zeros(2),
            dist=np.ones(2),
            extent=np.array([8.0, np.nan]),
        )
        labels = ["B"] + [a + str(k) for k in (26, 52, 66) for a in "EMU"]
        with b.c.d.offline():
            rows, local = b.geometry(
                [state] * 10,
                state["code"],
                state["direction"],
                labels,
                [26, 52, 66],
            )
        for k in (26, 52, 66):
            self.assertEqual(rows["B"]["joint" + str(k)], 0.5)
            self.assertEqual(local["union" + str(k)], 0)
            self.assertEqual(rows["M" + str(k) + "-E"]["gain"], 0)
        self.assertEqual(local["unionAll"], 0)


if __name__ == "__main__":
    unittest.main()
