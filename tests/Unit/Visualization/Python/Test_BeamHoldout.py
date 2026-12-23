# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose, assert_equal
from Test_BeamCalibration import namespace_features

from spectre.Visualization import BeamHoldout as h


class TestBeamHoldout(unittest.TestCase):
    def test_screen(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        from unittest.mock import patch

        ids = np.arange(12288)
        beams = SimpleNamespace(
            num_rows=16640, batches=[0, 1], arrays={}, metadata={}
        )
        rows = dict(
            RayIndex=ids,
            SampleId=ids * 0,
            PixelOffset=np.zeros((len(ids), 2)),
            RayStatus=np.where((ids % 128) == 1, 2, 1),
            BeamValid=ids != 1,
        )
        image = SimpleNamespace(
            rows=rows,
            footprints=dict(AngularJacobian=np.zeros((len(ids), 2, 2))),
        )
        index = SimpleNamespace(mask_code=ids < 48)
        with (
            patch.object(h.d, "load_beams", return_value=beams),
            patch.object(h.r, "read_plan"),
            patch.object(h.r, "check_baseline"),
            patch.object(h.r, "render_production", return_value=image),
            patch.object(h.r, "frame_index", return_value=index),
        ):
            _, _, _, masked, near = h.baseline()
            assert_equal(np.flatnonzero(masked), np.arange(48))
            assert_equal(np.flatnonzero(near[:128]), np.arange(5))
        geometry = SimpleNamespace(
            checks=dict(
                ProductionOwnerCheck=dict(Mismatches=0),
                DistanceInvariant=dict(Violations=0),
            )
        )
        features = SimpleNamespace(lam=np.array([[0.25, 0.75]]))
        masks = {
            rule.base: np.array([[True, False]]) for rule in h.r.RULES.values()
        }
        selected = {rule: np.array([True]) for rule in h.r.RULES.values()}
        with (
            TemporaryDirectory() as tmp,
            patch.object(h, "ROOT", Path(tmp)),
            patch.object(h, "IDS", ids[:2]),
            patch.object(
                h.cal, "compute_features", return_value=(features, geometry)
            ),
            patch.object(h.cal, "decide", return_value=(masks, selected, None)),
            patch.object(h.cal, "parent_footprints"),
            patch.object(h.r, "trusted_classes"),
        ):
            h.screen(beams, image, index, np.array([False, True]), near[:2])
            file = Path(tmp) / "screen.csv"
            data = pd.read_csv(file)
            assert_equal(data.E.to_numpy(), [True, False])
            assert_allclose(data.MWeight, [0.25, np.nan])
            data.loc[0, "EWeight"] = 0.001
            data.to_csv(file, index=False)
            with (
                patch.object(
                    h,
                    "baseline",
                    return_value=(
                        beams,
                        image,
                        index,
                        np.array([False, True]),
                        near[:2],
                    ),
                ),
                self.assertRaises(AssertionError),
            ):
                h.audit()

    def test_history_files(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        from unittest.mock import patch

        from matplotlib.figure import Figure

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            paths = [
                root / (key + "_request.h5")
                for key in ("B", "C", "D2", "E128", "E256")
            ]

            def request(file):
                return SimpleNamespace(
                    metadata=dict(CameraUpZ=1),
                    frame=0,
                    filter_radius=2,
                    resolution=(256, 192) if "E256_" in file else (128, 96),
                    parents=np.array([1]),
                    request_digest="req",
                    launches=np.empty((0, 3)),
                    ray_key="scene",
                )

            plan = dict(
                Cohort=dict(Parents=[1], MaskedRequestParents=[]),
                PlanDigest=h.d.DIGEST,
            )

            def read(file):
                if file.name == "C_frozen.json":
                    return json.dumps(
                        dict(Context=dict(RequestDigest="req"), Digest="cal")
                    )
                return json.dumps(
                    dict(plan=h.d.DIGEST, parents=[1], rayKey="scene")
                )

            with (
                patch.object(
                    Path,
                    "glob",
                    autospec=True,
                    side_effect=lambda path, pattern: (
                        paths if pattern == "*_request.h5" else []
                    ),
                ),
                patch.object(
                    Path, "read_text", autospec=True, side_effect=read
                ),
                patch.object(h.v, "read_request", side_effect=request),
                patch.object(h.r, "read_plan", return_value=plan),
            ):
                targets, history = h.targeted(dict(CameraUpZ=1))
                self.assertEqual(history["calibration"], "cal")
                self.assertEqual(
                    targets.run.tolist(), ["B", "C", "D2", "E128", "E256"]
                )
                assert_allclose(
                    targets.iloc[-1][["x", "y", "radius"]].to_numpy(float),
                    [0.25, -0.25, 1],
                )
            ids = np.arange(12288)
            data = pd.DataFrame(
                dict(
                    masked=ids == 0,
                    directDisk=ids == 1,
                    mirrorDisk=ids == 2,
                    targetedOnly=ids > 2,
                    E=ids == 0,
                    M=ids == 4,
                )
            )
            with (
                patch.object(h, "ROOT", root),
                patch.object(Figure, "savefig", autospec=True) as save,
            ):
                h.plot(data)
                fig, file = save.call_args.args
                self.assertEqual(file, root / "exclusions.png")
                assert_equal(
                    fig.axes[0].images[0].get_array()[0, :4], [3, 2, 1, 0]
                )
                self.assertEqual(
                    fig.axes[1].collections[1].get_label(), "Remaining (0)"
                )

    def test_legacy_and_extent(self):
        import tempfile
        from pathlib import Path
        from types import SimpleNamespace
        from unittest.mock import patch

        import h5py

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "legacy.h5"
            with h5py.File(path, "w") as file:
                file.attrs["InputSource.yaml"] = ["fixture"]
                dataset = file.create_dataset(
                    "Camera/Frame0.dat", data=[[1, 0], [0, 1]]
                )
                dataset.attrs["Legend"] = ["RayIndex", "Status"]
            self.assertEqual(
                h.legacy(path, 2),
                dict(
                    frame=0,
                    uniqueIds=2,
                    first=0,
                    last=1,
                    inputSource="fixture",
                    fields=["RayIndex", "Status"],
                    cameraAvailable=False,
                ),
            )
            with self.assertRaises(AssertionError):
                h.legacy(path, 3)
            with h5py.File(path, "w") as file:
                file["BeamRepairRows/RayIndex"] = [129, 129]
                file["BeamRepairRows/PixelOffset"] = [[0.5, 0], [0.1, 0.25]]
            with patch.object(Path, "glob", side_effect=[[], [], [], [path]]):
                result = h.experimental_positions({})
            assert_allclose(result.x, [1.5, 1.1])
            assert_equal(result.onLattice.to_numpy(), [True, False])
        with self.assertRaises(AssertionError):
            h.camera(dict(CameraUpZ=-1), dict(CameraUpZ=1))
        ids = np.array([0, 1])
        index = SimpleNamespace(
            rows=dict(RayIndex=ids, PixelOffset=np.zeros((2, 2))),
            classes=ids,
            footprints=dict(SkyMap=np.zeros((2, 3, 2))),
        )
        data = pd.DataFrame(dict(targetedOnly=[True, True], EWeight=[0.0, 0.0]))
        targets = pd.DataFrame(dict(x=[20], y=[20], radius=[1]))
        with (
            patch.object(h, "IDS", ids),
            patch.object(
                h.c,
                "grid",
                return_value=(
                    np.array([[0.0, 0.0], [0.5, 0]]),
                    np.array([0.75, 0.25]),
                ),
            ),
        ):
            self.assertEqual(
                h.verify_extent(index, data, targets),
                dict(maxWeight=0.0, maximumIndependent=0.25, possible=1),
            )
            data["EWeight"] = [0.26, 0]
            with self.assertRaises(AssertionError):
                h.verify_extent(index, data, targets)
        data = pd.DataFrame(
            dict(
                masked=[False, True],
                nearShadow=[True, False],
                E=[True, True],
                M=[False, True],
            )
        )
        for key in (
            "historical",
            "mirror",
            "directDisk",
            "mirrorDisk",
            "targetedOnly",
            "centerCompared",
            "eligible",
        ):
            data[key] = [True, False]
        counts = h.counts(data)
        self.assertEqual(
            counts["overlaps"], dict(centers=1, disks=1, union=1, bufferOnly=0)
        )
        self.assertEqual(counts["eligible"]["both"], 0)

    def test_census_noise(self):
        # A census removes spatial variance, never integration noise.
        y = np.array([[1.0, 3.0], [4.0, 8.0]])
        assert_allclose(h.variance([(2, y)], 2), [4.0, 1.25, 1.25])
        with self.assertRaisesRegex(ValueError, "Empty domain"):
            h.variance([], 0)
        with self.assertRaisesRegex(ValueError, "Invalid stratum"):
            h.variance([(2, y[:1])], 2)

    def test_history(self):
        centers = np.array([[10.0, 20.0], [20.0, 30.0]])
        assert_equal(h.reflect(h.reflect(centers)), centers)
        mapped, r = h.project(np.array([[21.0, 41.0]]), (256, 192))
        assert_equal(mapped, [[10.25, 20.25]])
        self.assertEqual(r, 1.0)
        assert_equal(
            h.disks(mapped + [[3.0, 0.0], [3.0001, 0.0]], mapped, r)[1],
            [True, False],
        )
        data = pd.DataFrame(dict(masked=h.IDS == 20))
        targets = pd.DataFrame(
            dict(x=[0.0, 0.0], y=[0.0, 0.0], radius=[2.0, 2.0])
        )
        h.ledger(data, targets, [17])
        assert_equal(
            data.eligible[[0, 4, 5, 17, 20, 95 * 128 + 4]].to_numpy(),
            [False, False, True, False, False, False],
        )
        self.assertEqual(data.historical.sum(), 1)
        self.assertEqual(data.mirror.sum(), 1)
        g = h.gate(data.targetedOnly, h.IDS == 4, h.IDS == 6)
        self.assertEqual(g["emptySelectors"], ["E"])
        self.assertEqual(g["matchedCostUpperBound"], 0)
        with self.assertRaises(AssertionError):
            h.camera({"Frame": 1}, {"Frame": 0})

    def test_thresholds(self):
        for rule in h.r.RULES.values():
            x = rule.thresholds[0]
            y = np.nextafter(x, np.inf)
            f = rule.fraction
            feat = namespace_features(
                [[f, 1 - f], [0.5, 0.5]],
                **{rule.kind: np.array([[y, x], [np.nan, y]])},
            )
            assert_equal(h.cal.parent_selection(rule, feat), [False, True])
        with h.d.offline(), self.assertRaises(AssertionError):
            h.d.rt.trace_reference_rays()
        with h.d.offline(), self.assertRaises(AssertionError):
            h.d.rt.trace_beams()

    def test_draw(self):
        self.assertEqual(
            h.units([1, 95 * 128 + 1, 3]), {1: [1, 95 * 128 + 1], 3: [3]}
        )
        groups = {(0, 0): [5], (4, 2): list(range(10, 110))}
        out = h.draw(groups)
        self.assertEqual(out[(0, 0)][1], 1.0)
        self.assertEqual(out[(4, 2)][1], 0.63)
        self.assertEqual(len(set(out[(4, 2)][0])), 63)
        assert_equal(
            out[(4, 2)][0],
            h.draw({k: v[::-1] for k, v in groups.items()})[(4, 2)][0],
        )
        self.assertEqual(h.draw({(2, 0): [1, 3]})[(2, 0)][1], 1.0)
        keys = np.array([[0, 0], [1, 0], [2, 0]])

        def digest():
            placement = h.r.greedy_placement(
                keys, [[0.0, 0.0]], [1.0], [1.0], 66
            )
            self.assertTrue(placement.saturated)
            assert_equal(placement.keys, [[0, 0]])
            return h.r._sha256_json(placement.keys.tolist())

        before = digest()
        h.draw(groups, seed=111)
        h.offsets(0, 1, 2)
        self.assertEqual(before, digest())

    def test_design(self):
        # 2 of 4 units with values 1,3 and a singleton census with mean 2.
        x = np.repeat([[1.0], [3.0]], 8, axis=1)
        y = np.array([[1.0, 3.0]])
        assert_allclose(h.variance([(4, x), (1, y)], 5), [2.0, 9 / 25, 1 / 25])
        assert_allclose(h.variance([(1, y)], 1), [2, 1, 1])
        with self.assertRaises(ValueError):
            h.variance([(2, y)], 2)
        # Fresh two-stage draws. Exact spatial variance is (1-2/4)*5/3/2,
        # integration variance is 1/(8*2).
        rng = np.random.default_rng(210)
        population = np.arange(4.0)
        samples = [
            h.variance(
                [
                    (
                        4,
                        rng.choice(population, 2, replace=False)[:, None]
                        + rng.normal(size=(2, 8)),
                    )
                ],
                4,
            )
            for _ in range(5000)
        ]
        mean, var, noise = np.array(samples).T
        truth = 5 / 12 + 1 / 16
        assert_allclose(
            [mean.mean(), mean.var(), var.mean(), noise.mean()],
            [1.5, truth, truth, 1 / 16],
            atol=0.025,
        )
        assert_allclose(h.variance([(4, x - x)], 4), [0, 0, 0])

    def test_points_and_bounds(self):
        assert_equal(h.bounds(1, 0, 0), (1, 1))
        assert_equal(h.bounds(0, 0, -1), (0, 0))
        assert_equal(h.bounds(1, 0, -1), (-1, 1))
        assert_equal(h.bounds(-1, 1, 0), (-1, 0))
        reference = h.offsets(0, 0, 3)
        assert_equal(reference, h.offsets(0, 0, 3))
        self.assertEqual(reference.shape, (512, 2))
        self.assertEqual((reference[:, 0] > 0).mean(), 0.5)
        self.assertLess(np.linalg.norm(reference, axis=1).max(), 2.0)
        self.assertFalse(np.array_equal(h.offsets(1, 0, 3), h.offsets(2, 0, 3)))
        for j, p in [(0, 4), (1, 3)]:
            self.assertFalse(np.array_equal(reference, h.offsets(0, j, p)))


if __name__ == "__main__":
    unittest.main()
