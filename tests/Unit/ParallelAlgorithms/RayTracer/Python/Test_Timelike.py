# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np

import spectre.RayTracer as rt


class TestTimelike(unittest.TestCase):
    def test_inertial(self):
        flat = rt.Minkowski()
        t = np.array([-1.0, 0.21, 1.0, 1.03, 4.0])
        x = np.array([2.0, 1.0, -1.0])
        u = np.array([1.25, 0.75, 0.0, 0.0])
        result = rt.integrate_timelike(flat, 1.0, x, u, t, proper_time=3.0)
        self.assertEqual(result.status, rt.TimelikeStatus.Success)
        self.assertEqual(result.branches, 2)
        self.assertGreater(result.accepted, 0)
        self.assertEqual(result.rejected, 0)
        self.assertGreater(result.min_step, 0)
        self.assertLessEqual(result.max_step, 1.0)
        self.assertGreater(result.evaluations, result.accepted)
        self.assertEqual([s.epoch for s in result.samples], list(t))
        initial = rt.integrate_timelike(flat, 1.0, x, u, [1.0])
        self.assertEqual(initial.branches, 0)
        self.assertEqual(initial.samples[0].position, list(x))
        t[:] = x[:] = u[:] = np.nan
        samples = result.samples
        del result
        states = []
        for s in samples:
            self.assertAlmostEqual(s.position[0], 2 + 0.6 * (s.epoch - 1))
            self.assertAlmostEqual(s.proper_time, 3 + 0.8 * (s.epoch - 1))
            self.assertEqual(s.four_velocity, [1.25, 0.75, 0, 0])
            self.assertEqual(s.lorentz_factor, 1.25)
            self.assertEqual(s.momentum, [0.6, 0, 0])
            self.assertEqual(s.rates, [0.6, 0, 0, 0, 0, 0, 0, 0.8])
            self.assertEqual(s.log_energy, 0)
            self.assertAlmostEqual(s.constraint, 0)
            self.assertAlmostEqual(s.normalization, 0)
            states.append(
                rt.ObserverState(
                    s.epoch,
                    s.position,
                    s.four_velocity,
                    [0.75, 1.25, 0, 0],
                    [0, 0, 0, 1],
                    [0, 0, -1, 0],
                )
            )
        seq = rt.CameraSequence(
            states, rt.PerspectiveProjection([50, 30]), [1, 1], True, 2.0
        )
        row = rt.trace_sequence(flat, seq, [3])[0]
        self.assertEqual(row["Frame"], 3)
        self.assertEqual(row["Epoch"], 1.03)
        self.assertAlmostEqual(row["State"][0, 0], 4.018)

    def test_validation(self):
        flat = rt.Minkowski()

        def run(u=(1, 0, 0, 0), times=(2.0,), **kwargs):
            return rt.integrate_timelike(
                flat, 1.0, [0, 0, 0], u, times, **kwargs
            )

        for times in (
            [],
            [1, 1],
            [2, 1],
            [np.nan],
            [np.inf],
            [1.0, 1.0 + 1.0e-18],
        ):
            with self.assertRaises(ValueError):
                run(times=times)
        for key in (
            "abs_tol",
            "rel_tol",
            "initial_step",
            "max_step",
            "max_trials",
        ):
            with self.assertRaises(ValueError):
                run(**{key: 0})
        for u in ([-1, 0, 0, 0], [np.nan, 0, 0, 0]):
            with self.assertRaises(ValueError):
                run(u)
        with self.assertRaises(TypeError):
            run([1, 0, 0])
        with self.assertRaises(TypeError):
            run(times=[[1.0, 2.0]])
        with self.assertRaises(ValueError):
            run(proper_time=np.inf)
        for u in ([1, 1, 0, 0], [1, 2, 0, 0], [1.000001, 0, 0, 0]):
            result = run(u)
            self.assertEqual(result.status, rt.TimelikeStatus.InvalidInitial)
            self.assertEqual(result.diagnostic_epoch, 1.0)
            self.assertTrue(result.message)
            self.assertEqual(result.samples, [])
            self.assertEqual(result.branches, 0)
        self.assertEqual(run(max_trials=1).status, rt.TimelikeStatus.WorkLimit)
        self.assertEqual(run().status, rt.TimelikeStatus.Success)

    def test_plunge(self):
        bg = rt.KerrSchild(1.0, [0.0, 0.0, 0.0])
        result = rt.integrate_timelike(
            bg,
            0.0,
            [2.0, 0.0, 0.0],
            [1.5, -1.0, 0.0, 0.0],
            [0.12, 0.5],
            initial_step=0.5,
            abs_tol=1.0e-12,
            rel_tol=1.0e-12,
        )
        self.assertEqual(result.status, rt.TimelikeStatus.Success)
        self.assertGreater(result.rejected, 0)
        for s in result.samples:
            self.assertLess(s.position[0], 2.0)
            self.assertAlmostEqual(
                s.four_velocity[1], -np.sqrt(2 / s.position[0]), places=9
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
