# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from types import SimpleNamespace

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamReversal as d


class TestBeamReversal(unittest.TestCase):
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
