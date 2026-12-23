# Distributed under the MIT License.
# See LICENSE.txt for details.

import os
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import numpy as np
import numpy.testing as npt
import Test_BeamCalibration as calibration
import Test_BeamNeighbors as fixtures

from spectre.Visualization import BeamRepair as repair
from spectre.Visualization.BeamCalibration import node_mask, parent_selection
from spectre.Visualization.BeamValidation import smooth_sky, white_sky


class CountingTracer(fixtures.FakeBeamTracer):
    def __init__(self):
        self.positions = []

    def trace(self, **kwargs):
        ray = kwargs["ray_indices"].astype(int)
        nx = fixtures.RESOLUTION[0]
        xy = np.column_stack((ray % nx, ray // nx)) + kwargs["pixel_offsets"]
        self.positions.extend(map(tuple, xy))
        return super().trace(**kwargs)


class TestBeamRepair(unittest.TestCase):
    def test_ordered_gains(self):
        # Unit-spaced candidates on the sixth-pixel lattice. Two equal
        # end gains precede the middle, then no positive gain remains.
        candidates = [[12, 0], [0, 0], [6, 0], [0, 0], [30, 0]]
        points = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]
        for weights, order, gains in [
            ([2, 1, 2], [0, 12, 6], [2, 2, 1]),
            ([2, 3, 2], [6, 0, 12], [3, 2, 2]),
        ]:
            result = repair.greedy_placement(
                candidates, points, weights, [1.0, 1.0, 1.0], 5, chunk_size=1
            )
            self.assertTrue(result.saturated)
            npt.assert_equal(result.gains, gains)
            npt.assert_equal(result.proxy, [sum(gains[i:]) for i in range(4)])
            for k in range(6):
                self.assertEqual(result.achieved(k), min(3, k))
                npt.assert_equal(result.prefix(k)[:, 0], order[:k])

    def test_lattice(self):
        disk = set(map(tuple, repair.disk_offsets()))
        self.assertEqual(
            disk,
            {
                (i, j)
                for i in range(-12, 13)
                for j in range(-12, 13)
                if i * i + j * j <= 144
            },
        )
        size = (3, 2)
        pool = repair.candidate_pool([0, 1, 1], size)
        self.assertEqual(len(pool), len(disk | {(i + 6, j) for i, j in disk}))
        encoded = repair.launch_encoding([[-12, 0], [3, 3], [24, 6]], size)
        npt.assert_array_equal(encoded["RayIndex"], [0, 4, 5])
        npt.assert_array_equal(encoded["Launch"], [[-2, 0], [0.5, 0.5], [4, 1]])
        rows = dict(
            RayIndex=[0, 1, 1, 1],
            PixelOffset=[[0.5, 0], [-0.5, 0], [1 / 3, 0], [1 / 3 + 1e-11, 0]],
        )
        keys, off = repair.existing_lattice_keys(rows, size)
        npt.assert_array_equal(keys, [[3, 0], [8, 0]])
        self.assertEqual(off, 1)
        npt.assert_array_equal(
            repair.coincident_keys(keys, [[0.5, 1e-16]]), [True, False]
        )
        with self.assertRaises(ValueError):
            repair.check_projection({"Projection": "Spherical(AngularExtent)"})

    def test_greedy(self):
        keys = repair.canonical_keys([[1, 0], [-1, 0], [0, 2], [1, 0]])
        z = np.array([[0.0, 0.0], [0.0, 0.31], [0.18, 0], [-0.18, 0]])
        a = np.array([1.0, 0.3, 0.2, 0.2])
        b = np.ones(4)
        result = repair.greedy_placement(keys, z, a, b, 6, 1)
        self.assertTrue(result.saturated)
        self.assertTrue(np.all(np.diff(result.proxy) <= 0))
        shorter = repair.greedy_placement(
            keys[::-1], z[::-1], a[::-1], b[::-1], 2
        )
        npt.assert_array_equal(shorter.keys, result.prefix(2))
        for key, gain in zip(result.keys, result.gains):
            gains = repair.dense_gains(keys, z, a, b)
            npt.assert_array_equal(key, keys[np.argmax(gains)])
            self.assertEqual(gain, max(gains))
            b = np.minimum(b, repair.squared_distances(z, key / 6))
        self.assertEqual(max(repair.dense_gains(keys, z, a, b)), 0)
        tie = repair.greedy_placement([[1, 0], [-1, 0]], [[0, 0]], [1], [1], 1)
        npt.assert_array_equal(tie.keys, [[-1, 0]])
        self.assertTrue(repair.greedy_placement([], [], [], [], 2).saturated)

    def test_rules(self):
        for rule in repair.RULES.values():
            cut = rule.thresholds[0]
            m = rule.fraction
            f = calibration.namespace_features(
                [[m, 1 - m], [0.5, 0.5]],
                **{
                    rule.kind: np.array(
                        [[cut + 1, cut], [np.nan, np.nextafter(cut, np.inf)]]
                    )
                },
            )
            npt.assert_array_equal(
                node_mask(rule.base, f), [[True, False], [False, True]]
            )
            npt.assert_array_equal(parent_selection(rule, f), [False, True])

    def test_workflow(self):
        with tempfile.TemporaryDirectory() as directory:
            self.path = lambda name: os.path.join(directory, name)
            fixture = calibration.TestBeamCalibration
            beams, _, request = fixture.request_and_rays(self)
            prefix = self.path("rows")
            tracer = CountingTracer()
            # Force two area arms to share every position in this fixture.
            with (
                fixtures.no_tracing(),
                patch.dict(
                    repair.ARMS, {"M-area": repair.Arm("M-area", "all", "area")}
                ),
            ):
                plan = repair.plan_repair(
                    request, beams, (0, 1, 3), ("U", "M-area"), chunk_size=1
                )
                path = self.path("plan.json")
                repair.write_plan(plan, path)
                plan = repair.read_plan(path)
                self.assertEqual(repair.write_plan(plan, path), "identical")
                self.assertEqual(len(plan["Launches"]), 3)
                self.assertFalse(
                    repair.coincident_keys(
                        repair.plan_launches(plan)["Keys"],
                        repair.exclusion_points(request),
                    ).any()
                )
            stale = CountingTracer()
            stale.metadata = lambda: dict(fixtures.flat_metadata(), AbsTol=0.5)
            with self.assertRaises(ValueError):
                repair.trace_repair(plan, beams, lambda: stale, prefix)
            self.assertFalse(stale.positions)

            def run(**kwargs):
                return repair.trace_repair(
                    plan, beams, lambda: tracer, prefix, **kwargs
                )

            self.assertEqual(run(max_budget=1)["Integrated"], 1)
            pilot = repair.read_study_rows(plan, [prefix])
            self.assertEqual(run(max_launches=1)["Integrated"], 1)
            self.assertEqual(run()["Integrated"], 1)
            self.assertEqual(len(set(tracer.positions)), 3)
            self.assertEqual(len(tracer.positions), 3)
            self.assertFalse(
                repair.trace_repair(plan, beams, self.fail, prefix)[
                    "TracerInitialized"
                ]
            )
            full = repair.read_study_rows(plan, [prefix, prefix])
            with fixtures.no_tracing():
                mask = repair.screen(beams, request.parents).index.mask_code
                frame = repair.union_frame(beams, full, [0], mask)
                npt.assert_array_equal(frame.index.mask_code, mask)
                rows = frame.index.rows
                row = np.argmax(rows["SampleId"])
                for status, outcome in (
                    (2, "failed"),
                    (repair._CAPTURED_CLASS, "captured"),
                ):
                    frame.index.classes[row] = status
                    frame.central[row] = repair.OUTCOMES.index(outcome)
                    owner, _ = repair.union_nearest(
                        frame,
                        np.array([int(rows["RayIndex"][row])]),
                        rows["PixelOffset"][[row]],
                        np.ones((1, 1)),
                    )
                    self.assertEqual(owner.owner_row.item(), row)
                    self.assertEqual(
                        owner.outcome.item(), repair.OUTCOMES.index(outcome)
                    )
            refs = fixture.rays(self, request, self.path("refs"))

            def score(rows):
                return repair.score_repair(
                    plan,
                    request,
                    beams,
                    rows,
                    lambda: refs,
                    {"white": white_sky, "smooth": smooth_sky},
                    node_data=True,
                )

            with fixtures.no_tracing():
                independent = repair.plan_repair(request, beams, (0, 1), ("U",))
                self.assertEqual(
                    independent["Arms"]["U"]["Launches"],
                    plan["Arms"]["U"]["Launches"][:1],
                )
                with self.assertRaises(ValueError):
                    repair.select_cohort([1, 2], [0, 0], [1])
                early = score(pilot)
                late = score(full)
                for name, table in early[3].items():
                    for field, array in table.items():
                        npt.assert_equal(array, late[3][name][field])
                data = late[1]["Quadratures"]["4x8"][repair.CONSERVATIVE]["U"]
                npt.assert_equal(
                    data["nominal:0"]["SolidAngle"],
                    data["nominal:3"]["SolidAngle"],
                )
                for terms in data["nominal:3"]["SignedFlux"].values():
                    npt.assert_allclose(
                        np.asarray(terms["FluxDifference"], float),
                        sum(
                            np.asarray(terms[k], float)
                            for k in (
                                "CommonSkyTerm",
                                "BeamOnlyTerm",
                                "RayOnlyTerm",
                            )
                        ),
                        atol=1.0e-14,
                        equal_nan=True,
                    )
                q = late[0]["Quadratures"]["4x8"]
                self.assertTrue(q["Closure"]["DirectionsEqualB"])
                for variant in q["Variants"].values():
                    self.assertEqual(
                        variant["Arms"]["U"]["nominal:1"]["Groups"],
                        variant["Arms"]["M-area"]["nominal:1"]["Groups"],
                    )
                repair.write_scores(self.path("scores"), *late, plan)
                with self.assertRaises(ValueError):
                    repair.write_scores(self.path("scores"), *late, plan)
            with h5py.File(
                repair.chunk_path(prefix, plan["Chunks"][0]["Id"]), "r+"
            ) as f:
                f[repair.CHUNK_GROUP]["PixelOffset"][0, 0] += 0.01
            with self.assertRaises(ValueError):
                run()

    def test_shadow(self):
        # Sky at x >= 0. A nearer captured anchor at -0.01 misclassifies
        # +0.01, but correctly shadows -0.02 on the unselected neighbor.
        x = np.array([[0.01], [-0.02], [0.3], [0.4]])
        sky = x >= 0
        nearer = abs(x + 0.01) < abs(x - 0.2)
        f = calibration.namespace_features(np.ones_like(x))
        f.parents = np.array([8, 2, 3, 6])

        def scores(visible, known):
            joint = visible & sky & known
            y = (visible != sky) & known
            return SimpleNamespace(
                known=known,
                joint=joint,
                y=y,
                h=y[:, 0].astype(float),
                visibility_complete=known[:, 0],
                alpha=np.where(joint, 0.1, np.nan),
                beam_captured_reference_sky=y & sky,
                beam_sky_reference_captured=y & ~sky,
                comparisons={},
                flux_error={},
            )

        all_nodes = np.ones_like(sky)
        base = scores(all_nodes, all_nodes)
        new = scores(~nearer, x != 0.4)
        owners = SimpleNamespace(
            sample_id=nearer.astype(int),
            ray_index=np.zeros_like(x),
            node_class=np.where(
                nearer, repair._CAPTURED_CLASS, repair._ESCAPED_CLASS
            ),
            extent=abs(x),
        )
        groups = {
            "All": all_nodes[:, 0],
            "Unselected": np.array([False, True, False, False]),
        }
        metrics = repair.level_metrics(
            f, base, new, owners, groups, {}, 1, 0, np.ones(4), ~all_nodes
        )
        group = metrics["Groups"]["All"]
        self.assertEqual(group["Visibility"]["NewlyWrong"], 1)
        self.assertEqual(group["Visibility"]["NewlyUnknown"], 1)
        self.assertEqual(group["Visibility"]["CompletedBounds"], [1, 2])
        self.assertEqual(group["Angles"]["LostWeight"], 2)
        self.assertEqual(
            metrics["Groups"]["Unselected"]["Visibility"]["Net"], 1
        )
        self.assertEqual(
            repair.oracle(f, base, {})["Visibility"]["Order"], [2, 3, 6, 8]
        )


if __name__ == "__main__":
    unittest.main()
