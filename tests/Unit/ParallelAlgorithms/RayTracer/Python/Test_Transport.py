# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np

import spectre.RayTracer as rt


def axes(event):
    return np.array([event.four_velocity, event.forward, event.up, event.right])


def circular(a, r):
    rho = np.hypot(r, a)
    omega = 1 / (r**1.5 + a)
    x = np.array([rho, 0.0, 0.0])
    l = np.array([1.0, r / rho, -a / rho, 0.0])
    metric = np.diag([-1.0, 1.0, 1.0, 1.0]) + 2 / r * np.outer(l, l)
    e = np.array(
        [
            [1.0, 0.0, rho * omega, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0, 0.0],
        ]
    )
    for i, v in enumerate(e):
        for j in range(i):
            v -= (-1 if j == 0 else 1) * (v @ metric @ e[j]) * e[j]
        v /= np.sqrt(abs(v @ metric @ v))
    return rt.ObserverState(0.0, x, *e), omega


class TestTransport(unittest.TestCase):
    def test_flat(self):
        flat = rt.Minkowski()
        e = np.eye(4)[[0, 1, 3, 2]]
        e[3] *= -1
        original = e.copy()
        event = rt.ObserverState(1.0, [0, 0, 0], *e)
        ts = np.array([-0.1, 1.0, 1.4, 3.0])
        result = rt.transport_observer(flat, event, ts, proper_time=4.0)
        self.assertEqual(result.orbit.branches, 2)
        self.assertAlmostEqual(result.orbit.samples[-1].proper_time, 6.0)
        self.assertEqual([o.epoch for o in result.observers()], list(ts))
        ts[:] = e[:] = np.nan
        f = result.frames[-1]
        del result
        self.assertEqual(f.raw.epoch, 3.0)
        np.testing.assert_array_equal(axes(f.event), original)
        self.assertTrue(f.raw_valid and f.right_handed)
        self.assertEqual(f.rates, [0.0] * 12)
        self.assertEqual(f.energy_scale, 1.0)
        for residual in [
            f.gram_ratio,
            f.orthogonality,
            f.spatial_error,
            f.normalization,
            f.velocity_change,
            f.axis_change,
        ]:
            self.assertEqual(residual, 0.0)
        self.assertEqual(
            rt.transport_observer(flat, event, [1.0]).orbit.accepted, 0
        )
        for times in ([], [1.0, 1.0], [np.nan]):
            with self.assertRaises(ValueError):
                rt.transport_observer(flat, event, times)
        bad = rt.ObserverState(1.0, event.position, *original[:3], -original[3])
        fail = rt.transport_observer(flat, bad, [1.0, 2.0], restore=True)
        self.assertEqual(fail.orbit.status, rt.TimelikeStatus.InvalidInitial)
        self.assertEqual(fail.frames, [])
        with self.assertRaises(RuntimeError):
            fail.observers()

    def test_handoff(self):
        flat = rt.Minkowski()
        projection = rt.PerspectiveProjection([60.0, 40.0])

        def sequence(up, right):
            initial = rt.ObserverState(
                0.0, [0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], up, right
            )
            result = rt.transport_observer(
                flat, initial, [-1.0, 0.0, 2.5], restore=True
            )
            self.assertTrue(all(f.raw_valid for f in result.frames))
            return rt.CameraSequence(
                result.observers(), projection, [3, 1], True, 30.0
            )

        normal = sequence([0, 0, 0, 1], [0, 0, -1, 0])
        rolled = sequence([0, 0, 1, 0], [0, 0, 0, 1])
        a, b = [
            rt.TraceSession(flat, seq.resolve(2), 20.0, frame=2)
            for seq in (normal, rolled)
        ]
        self.assertNotEqual(a.ray_key, b.ray_key)
        self.assertNotEqual(a.beam_key, b.beam_key)
        idx = np.array([1], dtype=np.uintp)
        offset = np.array([[0.3, 0.0]])
        before = a.trace_beams(idx, offset, idx)
        other = b.trace_beams(idx, offset, idx)
        self.assertTrue(before["BeamValid"][0] and other["BeamValid"][0])
        self.assertLess(before["SkyDirection"][0, 1], 0.0)
        self.assertGreater(other["SkyDirection"][0, 2], 0.0)
        rows = rt.trace_sequence(flat, normal, [2, 0, 2])
        np.testing.assert_array_equal(rows[0]["State"], rows[2]["State"])
        self.assertEqual([r["Epoch"] for r in rows], [2.5, -1.0, 2.5])

    def test_rotation(self):
        for a, r in [(0.0, 10.0), (0.5, 7.0), (-0.5, 10.0)]:
            bg = rt.KerrSchild(1.0, [0.0, 0.0, a])
            event, omega = circular(a, r)
            period = 2 * np.pi / omega
            times = [0.0, 0.2 * period, period]
            raw = rt.transport_observer(bg, event, times)
            self.assertEqual(raw.orbit.status, rt.TimelikeStatus.Success)
            self.assertFalse(raw.frames[-1].raw_valid)
            with self.assertRaises(ValueError):
                raw.observers()
            fixed = rt.transport_observer(bg, event, times, restore=True)
            seq = rt.CameraSequence(
                fixed.observers(),
                rt.PerspectiveProjection([60.0, 40.0]),
                [3, 1],
                True,
                3.0,
            )
            self.assertEqual(
                rt.TraceSession(bg, seq.resolve(2), 30.0, frame=2).metadata[
                    "Epoch"
                ],
                period,
            )
            for i, t in enumerate(times):
                f = fixed.frames[i]
                np.testing.assert_array_equal(
                    axes(f.raw), axes(raw.frames[i].raw)
                )
                theta = omega * t
                angle = theta * np.sqrt(1 - 3 / r + 2 * a / r**1.5)
                pred = axes(event)
                c, s = np.cos(theta), np.sin(theta)
                pred[:, 1:3] = pred[:, 1:3] @ np.array([[c, s], [-s, c]])
                c, s = np.cos(angle), np.sin(angle)
                pred[[1, 3]] = np.array([[c, s], [-s, c]]) @ pred[[1, 3]]
                np.testing.assert_allclose(
                    axes(f.event), pred, atol=5.0e-8, rtol=0.0
                )
            sparse = rt.transport_observer(bg, event, [period])
            np.testing.assert_array_equal(
                axes(sparse.frames[0].raw), axes(raw.frames[-1].raw)
            )

    def test_plunge(self):
        bg = rt.KerrSchild(1.0, [0.0, 0.0, 0.0])
        event = rt.ObserverState(
            0.0,
            [2.0, 0.0, 0.0],
            [1.5, -1.0, 0.0, 0.0],
            [-0.5, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0, 0.0],
        )
        result = rt.transport_observer(bg, event, [0.0, 0.4], restore=True)
        last = result.observers()[-1]
        r = last.position[0]
        self.assertLess(r, 2.0)
        ut, ur = last.four_velocity[:2]
        np.testing.assert_allclose(
            last.forward,
            [2 / r * ut + (1 + 2 / r) * ur, 1.0, 0.0, 0.0],
            atol=2.0e-10,
            rtol=0.0,
        )

    def test_inclined(self):
        bg = rt.KerrSchild(1.0, [0.0, 0.0, 0.5])
        event, _ = circular(0.5, 10.0)
        e = axes(event)
        e[[0, 2]] = np.array([[1.25, 0.75], [0.75, 1.25]]) @ e[[0, 2]]
        start = rt.ObserverState(0.0, event.position, *e)
        last = rt.transport_observer(
            bg, start, [0.1, 5.0], restore=True
        ).observers()[-1]
        self.assertGreater(last.position[2], 0.0)
        back = rt.transport_observer(bg, last, [0.0], restore=True).observers()[
            0
        ]
        np.testing.assert_allclose(axes(back), e, atol=1.0e-9, rtol=0.0)
        np.testing.assert_allclose(
            back.position, event.position, atol=1.0e-9, rtol=0.0
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
