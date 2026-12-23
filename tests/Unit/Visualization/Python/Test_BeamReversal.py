# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from types import SimpleNamespace

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamReversal as d


class TestBeamReversal(unittest.TestCase):
    def test_leading_target(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import Mock, patch

        import pandas as pd

        parents = np.arange(27)
        z = np.zeros((27, 1), int)
        req = SimpleNamespace(
            parents=parents,
            resolution=(128, 96),
            quadratures=[(16, 32), (8, 16)],
        )
        arm = "M-risk"
        keys = [[i, 0] for i in range(66)]
        plan = dict(
            Cohort=dict(Parents=parents),
            Arms={arm: dict(Launches=keys, Targets=[1])},
        )
        owner = SimpleNamespace(
            ray_index=z,
            sample_id=z,
            direction=np.broadcast_to([1.0, 0.0, 0.0], (27, 1, 3)),
            outcome=z,
            visibility_conflict=z.astype(bool),
            distance2=z,
        )
        g = SimpleNamespace(
            nearest=owner, production=owner, nodes=np.zeros((1, 2))
        )
        screen = SimpleNamespace(
            cohort=parents, trusted=None, index=SimpleNamespace(mask_code=z)
        )
        lookup = Mock()
        lookup.get.return_value = (
            np.ones(27, bool),
            dict(SkyDirection=owner.direction),
        )
        levels = {
            key: dict(
                Groups=dict(
                    All=dict(
                        Visibility=dict(Total=0),
                        Angles=dict(Paired=dict(RMS=0)),
                        Flux={},
                    )
                )
            )
            for key in ("nominal:0", "nominal:26", "nominal:52", "common:104")
        }
        summary = dict(
            Quadratures={
                grid: dict(Variants={"Conservative": dict(Arms={arm: levels})})
                for grid in d.GRIDS
            }
        )
        nodes = {
            f"{grid}/{arm}/{key}": dict(
                OwnerRayIndex=z, OwnerSampleId=z, Alpha=z
            )
            for grid in d.GRIDS
            for key in levels
        }

        def compare(ctx, old, new, kind):
            grid, arm, k = ctx[6]
            # Decoys at earlier costs and steps must be excluded.
            net = (
                [10.0, 0.0]
                if k != 66 or kind == "step"
                else ([0.125, -0.5] if grid == "16x32" else [0.0, 0.0])
            )
            table = pd.DataFrame(
                dict(
                    target=[1, 2],
                    i=[1, 2],
                    j=[0, 0],
                    net=net,
                    changedKnown=1.0,
                    texture_credit=0.0,
                    grid=grid,
                    arm=arm,
                    comparison=kind,
                    k=k,
                )
            )
            return dict(newRMS=0, newH=0), [table, table, table.iloc[:0]], []

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "report"

            def verify(path):
                (path / "checks.json").write_text("{}")
                return plan, None, req, None, lookup, summary, nodes

            with (
                patch.object(d, "verify", verify),
                patch.object(d, "ARMS", (arm,)),
                patch.object(d.r, "SKIES", {}),
                patch.object(d.r, "screen", return_value=screen),
                patch.object(d.r, "render_production"),
                patch.object(d.r, "frame_index"),
                patch.object(
                    d.r,
                    "compute_features",
                    return_value=(SimpleNamespace(lam=z + 1), g),
                ),
                patch.object(
                    d.r,
                    "_request_node_table",
                    return_value=np.zeros((27, 1, 5)),
                ),
                patch.object(d.r, "reference_outcomes", return_value=z),
                patch.object(d.r, "_launch_ids", return_value=[]),
                patch.object(d.r, "union_frame"),
                patch.object(d.r, "union_nearest", return_value=(owner, None)),
                patch.object(d, "compare", compare),
                patch.object(d, "plot") as plot,
            ):
                d.main(out)
                self.assertEqual(plot.call_args.args[2], [2, 3925])
                rows = pd.read_csv(out / "gap.csv").query("group=='target'")
                npt.assert_equal(rows.gap.to_numpy(), [0.125, -0.5])

    def test_archive_validation(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        import h5py

        plan = dict(
            PlanDigest=d.DIGEST,
            Cohort=dict(MaskedRequestParents=[3381], Parents=list(range(27))),
            Screening=dict(Overlap=dict(Both=9, MOnly=4, EOnly=4, Neither=10)),
        )
        beams = SimpleNamespace(num_rows=16640, batches=[0, 1])
        req = SimpleNamespace(ray_fingerprint="fixture")
        study = SimpleNamespace(available=list(range(391)))
        summary = dict(Untraced=[], gain=-0.25)

        def score(plan, req, beams, study, lookup, *args, **kwargs):
            self.assertEqual(lookup(), "known")
            return (
                summary,
                {},
                [dict(gain=-0.25)],
                {"fine": {"Net": np.array([-0.25])}},
            )

        with (
            TemporaryDirectory() as tmp,
            patch.object(d, "ROOT", Path(tmp)),
            patch.object(d.r, "read_plan", return_value=plan),
            patch.object(d, "load_beams", return_value=beams),
            patch.object(d.r, "read_request", return_value=req),
            patch.object(d, "warning", return_value=[]),
            patch.object(d.r, "read_study_rows", return_value=study),
            patch.object(
                d.r,
                "plan_launches",
                return_value=dict(Keys=[[i, 0] for i in range(391)]),
            ),
            patch.object(d.r, "read_reference_files", return_value="known"),
            patch.object(d.r, "score_repair", side_effect=score),
            patch.object(d.r, "summary_table", return_value=["gain -0.25"]),
        ):
            root = Path(tmp)
            (root / "C_full_summary.json").write_text('{"gain":-0.25}')
            (root / "C_full_parents.json").write_text("{}")
            (root / "C_full_arms.csv").write_text("gain\n-0.25\n")
            (root / "C_full_table.txt").write_text("gain -0.25\n")
            with h5py.File(root / "C_full_nodes.h5", "w") as h:
                h.attrs["PlanDigest"] = d.DIGEST
                h["fine/Net"] = [-0.25]
            self.assertEqual(d.verify(root)[4], "known")
            self.assertEqual(
                json.loads((root / "checks.json").read_text())["groups"], 1
            )
            with h5py.File(root / "C_full_nodes.h5", "r+") as h:
                h["fine/Net"][0] = 0.25
            with self.assertRaises(AssertionError):
                d.verify(root)

    def test_warning_and_plot(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        import pandas as pd
        from matplotlib.figure import Figure

        captured = np.array([False])
        rows = dict(
            RayIndex=np.array([9]),
            SampleId=np.array([0]),
            RayStatus=np.array([2]),
            BeamValid=captured,
            PixelOffset=np.zeros((1, 2)),
        )
        image = SimpleNamespace(
            rows=rows,
            pixel_solid_angle=np.ones((1, 10)),
            quadrature=(1, 2, 2),
            footprints=dict(
                AngularJacobian=np.full((1, 2, 2), np.nan),
                SingularValues=np.zeros((1, 2)),
                SkyMap=np.zeros((1, 3, 2)),
                Parity=np.ones(1),
            ),
        )
        plan = dict(
            Cohort=dict(Source="synthetic", Parents=[9]),
            Inputs=dict(Request=dict(Path="fixture")),
            PlanDigest=d.DIGEST,
        )

        def replay(req, beams, **kwargs):
            d.v.central_footprints(image)
            self.assertTrue(
                np.isnan(np.linalg.det(image.footprints["AngularJacobian"])[0])
            )
            return plan

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            with (
                patch.object(d.r, "read_cohort", return_value=[9]),
                patch.object(d.r, "plan_repair", side_effect=replay) as call,
                patch.object(d.r, "write_plan") as write,
            ):
                result = d.warning(root, plan, "beams", "request")
                self.assertEqual(
                    result,
                    [
                        dict(
                            RayStatus=2,
                            BeamValid=False,
                            finiteEntries=0,
                            rows=1,
                        )
                    ],
                )
                self.assertEqual(call.call_count, 2)
                self.assertEqual(call.call_args.kwargs["cohort"], [9])
                write.assert_called_once_with(
                    plan, str(root / "replay_plan.json")
                )
                self.assertEqual(
                    pd.read_csv(root / "unavailable.csv").RayIndex.item(), 9
                )
            panel = tuple(
                np.array([value]) for value in (1, 0, 0.25, 1, True, 1)
            )
            with patch.object(Figure, "savefig", autospec=True) as save:
                d.plot(
                    root,
                    "M",
                    [1],
                    {("M", grid, 1): panel for grid in ("16x32", "8x16")},
                    np.array([[6, 0]]),
                )
                fig, file = save.call_args.args
                self.assertEqual(file, root / "M.png")
                npt.assert_equal(fig.axes[0].collections[3].get_sizes(), [2008])
                npt.assert_equal(
                    fig.axes[0].collections[-1].get_offsets(), [[1, 0]]
                )
            with (
                patch.object(
                    d.r, "read_plan", return_value=dict(PlanDigest="foreign")
                ),
                self.assertRaises(AssertionError),
            ):
                d.main(root / "new")

    def test_attribution(self):
        import json
        import tempfile
        from pathlib import Path

        import pandas as pd

        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "result.json"
            d.dump(file, dict(gain=np.array([0.25, np.nan])))
            self.assertEqual(
                json.loads(file.read_text()), dict(gain=[0.25, None])
            )
            with self.assertRaises(AssertionError):
                d.check({"x": [0.5]}, {"x": [0.25]})
        with self.assertRaisesRegex(ValueError, "increasing"):
            d.distance_change(np.array([1.0]), np.array([1.1]))
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            d.light(np.ones((1, 3)), np.array([4]))
        w = np.array([[0.75, 0.25], [0.25, 0.75]])
        z = np.zeros_like(w)
        f = SimpleNamespace(
            lam=w,
            parents=np.array([0, 1]),
            resolution=(128, 96),
            extent=z,
            residual_median=z,
            d_opp=z,
        )
        g = SimpleNamespace(
            nodes=np.zeros((2, 2)), solid_angle=np.array([1.0, 2.0])
        )
        direction = np.broadcast_to([1.0, 0.0, 0.0], (2, 2, 3))
        ref = z.astype(int)
        states = []
        for i, code in enumerate([[[1, 0], [0, 0]], [[0, 0], [1, 0]]]):
            owner = SimpleNamespace(
                ray_index=ref + i,
                sample_id=ref,
                owner_offset=np.zeros_like(direction[..., :2]),
                direction=direction,
                outcome=np.array(code),
                distance2=z + 1 - i,
                tie_count=ref + 1,
                extent=z,
                visibility_conflict=z.astype(bool),
            )
            states.append(d.state(owner, ref, direction))
        ctx = (
            f,
            g,
            np.ones_like(ref),
            d.light(direction, ref),
            np.array([[6, 0]]),
            np.array([True, False]),
            ("16x32", "M", 1),
            np.ones(2),
            {(6, 0): 1},
        )
        npt.assert_equal(d.physical(states[1]["owner"], 128)[0, 0], [1, 0])
        row, (parents, launches, details), _ = d.compare(ctx, *states, "prefix")
        npt.assert_equal(parents.net.to_numpy(), [0.75, -0.25])
        npt.assert_equal(launches.net.to_numpy(), [0.5])
        npt.assert_equal(details["rank"].to_numpy(), [1] * 4)
        self.assertEqual(row["white_credit"], 3 * (0.75**2 - 0.5**2))
        self.assertEqual(row["joint"], 1.0)
        coarse = parents.assign(grid="8x16", net=0.0)
        parts = d.decompose(
            pd.concat([parents, coarse]), ["target"], "M", "target"
        )
        self.assertEqual([part["gap"] for part in parts], [0.75, -0.25])

    def test_unpaired_mass(self):
        cases = d.visibility(
            np.array([1, 0, -1, 1]),
            np.array([-1, 1, 0, 0]),
            np.array([0, 0, 0, 0]),
        )
        npt.assert_equal(cases["lost"], [1, 0, 0, 0])
        npt.assert_equal(cases["restored"], [0, 0, 1, 0])
        npt.assert_equal(cases["corrected"], [0, 0, 0, 1])
        npt.assert_equal(cases["newWrong"], [0, 1, 0, 0])
        parts = d.split((0.5, 0.25), (0.25, -0.125))
        self.assertEqual(parts["weight"], 0)
        self.assertEqual(parts["rate"], 0.375)
        self.assertEqual(d.split((0, 0), (0.25, -0.125))["single"], 0.125)

    def test_reversal(self):
        weights = np.array([0.75, 0.25])
        gains = []
        for ref in (np.array([1, 0]), np.array([0, 1])):
            x = d.visibility(np.zeros(2), np.ones(2), ref)
            gains.append(weights @ x["corrected"] - weights @ x["newWrong"])
        self.assertEqual(gains, [0.5, -0.5])
        self.assertEqual(d.split((1, 0.5), (1, -0.5))["rate"], 1)
        self.assertEqual(d.split((1, 0.5), (0, 0))["single"], 0.5)
        self.assertIsNone(d.split((0, 0), (1, 0.5))["rf"])
        x = d.visibility(np.array([-1, 0]), np.array([1, -1]), np.ones(2))
        self.assertTrue(x["lost"][1] and x["restored"][0])
        self.assertFalse(x["corrected"].any())

    def test_prefix_ownership(self):
        from Test_BeamNeighbors import synthetic_frame

        with d.offline():
            for k in range(3):
                offsets = [[0, 0], [0, 0], [0.25, 0], [0.375, 0]][: k + 2]
                index = synthetic_frame((2, 1), [0, 1, 0, 0][: k + 2], offsets)[
                    -1
                ]
                owner = d.r.nearest_owners(
                    index, [0], [[0.5, 0]], np.array([[0.25]])
                )
                row = owner["Row"].item()
                self.assertEqual(index.rows["SampleId"][row], k)
                self.assertEqual(owner["TieCount"].item(), 2 if k == 0 else 1)
                self.assertEqual(index.rows["RayIndex"][row], 0)

    def test_angle(self):
        change, strict = d.distance_change(
            np.ones(4), np.array([0.5, 1, 0.2, 0.3])
        )
        a = d.angular(
            np.array([0.1, 0.1, np.nan, 0.2]),
            np.array([0.2, 0.2, 0.3, np.nan]),
            strict,
        )
        npt.assert_equal(a["worse"], [True, False, False, False])
        self.assertEqual(a["skyLost"].sum(), 1)
        self.assertEqual(a["skyGained"].sum(), 1)
        with self.assertRaises(ValueError):
            d.distance_change(np.ones(1), np.array([2.0]))

    def test_flux(self):
        u = np.array([[[1.0, 0, 0], [-1, 0, 0]]])
        z = np.array([[[0.5, 0, 0], [0.5, 0, 0]]])
        mass = np.array([[0.5, 0.5]])
        a, t, l = d.flux(u, mass)
        b, s, m = d.flux(z, mass)
        self.assertTrue(t > s and l < m)
        npt.assert_allclose(d.attribution(a, b, z - u, mass), [[0.125, -0.375]])
        self.assertEqual(
            d.attribution(a, b, z - u, mass).sum(), (l * l - m * m).item()
        )
        self.assertIsNone(d.ratio(1, 0))

    def test_offline(self):
        with d.offline():
            for f in (
                d.rt.initialize,
                d.rt.KerrSchild,
                d.rt.trace_beams,
                d.rt.trace_reference_rays,
            ):
                with self.assertRaises(AssertionError):
                    f()
            plan = {
                "LaunchColumns": [
                    "I",
                    "J",
                    "RayIndex",
                    "SampleId",
                    "OffsetRight",
                    "OffsetDown",
                ],
                "Launches": [[1, 0, 0, 1, 1 / 6, 0], [2, 0, 0, 2, 2 / 6, 0]],
                "Arms": {
                    "a": {"Launches": [[1, 0], [2, 0]]},
                    "b": {"Launches": [[2, 0]]},
                },
            }
            plan["LaunchColumns"].extend(["Level", "Group", "Clamped"])
            for row in plan["Launches"]:
                row.extend([2, 0, False])
            ids = d.r._launch_ids
            self.assertEqual(ids(plan, "a", 1), [0])
            self.assertEqual(ids(plan, "a", 2)[1:], ids(plan, "b", 1))

            def stage(k):
                return dict(
                    owner=SimpleNamespace(
                        ray_index=np.array([0]),
                        sample_id=np.array([ids(plan, "a", k)[-1]]),
                        direction=np.ones((1, 3)),
                    ),
                    code=np.zeros(1),
                )

            self.assertTrue(d.changes(stage(1), stage(2))[0])


if __name__ == "__main__":
    unittest.main()
