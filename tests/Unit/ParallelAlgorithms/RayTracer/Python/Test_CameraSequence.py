# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import h5py
import numpy as np
import numpy.testing as npt

import spectre.RayTracer as rt
from spectre.RayTracer.ReadBeams import read_beams
from spectre.Visualization.BeamRefinement import (
    load_beams,
    plan_refinement,
    write_plan,
)


def event(t, x=0.0, roll=0.0, speed=0.0):
    g = 1 / np.sqrt(1 - speed**2)
    c, s = np.cos(roll), np.sin(roll)
    return rt.ObserverState(
        t,
        [x, 0, 0],
        [g, g * speed, 0, 0],
        [g * speed, g, 0, 0],
        [0, 0, s, c],
        [0, 0, -c, s],
    )


def sequence(states):
    return rt.CameraSequence(
        states, rt.PerspectiveProjection([60, 40]), [3, 1], True, 30.0
    )


class TestCameraSequence(unittest.TestCase):
    def test_timeline(self):
        x = np.array([1.0, 2.0, 3.0])
        legs = np.eye(4)[[0, 1, 3, 2]]
        legs[3] *= -1.0
        states = [rt.ObserverState(0.1 * i, x, *legs) for i in range(11)]
        seq = sequence(states)
        states.clear()
        x[:] = np.nan
        legs[:] = 0.0
        self.assertEqual(len(seq), 11)
        self.assertEqual(seq.state(10).position, [1.0, 2.0, 3.0])
        accumulated = 0.0
        for _ in range(10):
            accumulated += 0.1
        self.assertNotEqual(accumulated, seq.state(10).epoch)
        flat = rt.Minkowski()
        rows = rt.trace_sequence(
            flat, seq, frames=[10, 3, 10], num_output_steps=2
        )
        self.assertEqual([r["Frame"] for r in rows], [10, 3, 10])
        self.assertEqual([r["Epoch"] for r in rows], [1.0, 0.1 * 3, 1.0])
        npt.assert_array_equal(rows[0]["History"], rows[2]["History"])
        self.assertEqual(rows[0]["History"].shape, (3, 2, 7))
        self.assertEqual(rows[0]["History"][1, 0, 6], 0.0)
        npt.assert_allclose(rows[0]["State"][1], [31, 2, 3, -1, 0, 0, 0])
        isolated = seq.resolve(10)
        with self.assertRaisesRegex(ValueError, "different sequence frame"):
            rt.trace_frame(flat, isolated, frame=3)
        with self.assertRaises(ValueError):
            rt.TraceSession(flat, isolated, 20.0, frame=0)
        npt.assert_array_equal(
            rt.trace_frame(flat, isolated, frame=10)[0], rows[0]["State"]
        )
        for times in ([], [1.0, 1.0], [1.0, 0.0], [np.nan], [np.inf]):
            with self.assertRaises(ValueError):
                sequence([event(t) for t in times])
        with self.assertRaises(TypeError):
            sequence([event(0.0), None])
        with self.assertRaises(IndexError):
            seq.resolve(11)
        with self.assertRaises(TypeError):
            rt.trace_sequence(flat, seq, frames=[-1])
        with self.assertRaises(TypeError):
            rt.trace_sequence(flat, seq, frames=[1.5])
        with self.assertRaises(ValueError):
            rt.trace_sequence(flat, seq, num_output_steps=1)
        self.assertEqual(rt.trace_sequence(flat, seq, frames=[]), [])

    def test_screen(self):
        flat = rt.Minkowski()
        seq = rt.CameraSequence(
            [event(0.0), event(2.0)],
            rt.OrthographicProjection([2.0, 3.0]),
            [3, 3],
            True,
            1.0,
            only_upper_half=True,
        )
        row = rt.trace_sequence(flat, seq, [1])[0]
        self.assertEqual(row["State"].shape, (6, 7))
        self.assertNotIn("History", row)
        screen = seq.resolve(1)
        with self.assertRaisesRegex(ValueError, "no angular beam"):
            rt.trace_beams(flat, screen, 20.0, frame=1, num_ranks=10)
        for call, args in (
            (rt.TraceSession, ()),
            (rt.trace_reference_rays, ([0], [[0.0, 0.0]])),
            (rt.trace_light_beams, ([[0.0, 0.0]],)),
            (rt.trace_reference_beams, ([[0.0, 0.0]],)),
        ):
            with self.assertRaisesRegex(
                (RuntimeError, ValueError),
                "projection|[Oo]rthographic|angular beam",
            ):
                call(flat, screen, *args, 20.0, frame=1)

    def test_output(self):
        flat = rt.Minkowski()
        a, b, c = event(1.0), event(2.0, 1.0), event(4.5, 2.0)
        reflected = rt.ObserverState(
            2.0,
            b.position,
            b.four_velocity,
            b.forward,
            b.up,
            np.negative(b.right),
        )
        seq = sequence([a, b, c])
        with tempfile.TemporaryDirectory() as tmp:
            for path in (Path(tmp) / "bad.dat", Path(tmp) / "absent/a.h5"):
                with self.assertRaisesRegex(ValueError, "new .h5"):
                    rt.trace_sequence(flat, seq, output_file_name=str(path))
                self.assertFalse(path.exists())
            path = Path(tmp) / "first.h5"

            def run(camera, frames):
                return rt.trace_sequence(
                    flat,
                    camera,
                    frames=frames,
                    output_file_name=str(path),
                    num_output_steps=3,
                )

            with self.assertRaises(IndexError):
                run(seq, [0, 3])
            with self.assertRaises(ValueError):
                run(seq, [0, 0])
            self.assertFalse(path.exists())
            with self.assertRaisesRegex(ValueError, "handedness"):
                run(sequence([a, reflected, c]), None)
            with h5py.File(path) as saved:
                self.assertEqual(list(saved["Camera"]), ["Frame0.dat"])
                self.assertEqual(list(saved["RayTraces"]), ["Frame0"])
            before = path.read_bytes()
            with self.assertRaisesRegex(ValueError, "new .h5"):
                run(seq, [1])
            self.assertEqual(path.read_bytes(), before)
            path = Path(tmp) / "retry.h5"
            result = run(seq, [2, 1])
            with h5py.File(path) as saved:
                for row in result:
                    f = row["Frame"]
                    values = saved[f"Camera/Frame{f}.dat"][:]
                    npt.assert_array_equal(values[:, 0], np.arange(3))
                    npt.assert_array_equal(values[:, 1], row["RayStatus"])
                    npt.assert_array_equal(values[:, 2:], row["State"])
                    npt.assert_array_equal(
                        saved[f"RayTraces/Frame{f}/Ray1.dat"][:],
                        row["History"][1],
                    )
            empty = rt.trace_sequence(flat, seq, [1], rank=0, num_ranks=4)
            self.assertEqual(empty[0]["State"].shape, (0, 7))
            self.assertEqual(empty[0]["FirstRay"], 0)

    def test_identity(self):
        flat = rt.Minkowski()

        def session(a, b):
            return rt.TraceSession(
                flat, sequence([a, b]).resolve(1), 20.0, frame=1
            )

        a, b = event(0.0), event(2.0)
        base = session(a, b)
        same = session(event(-1.0, 3.0), b)
        self.assertEqual(base.ray_key, same.ray_key)
        self.assertEqual(base.beam_key, same.beam_key)
        for changed in (
            event(np.nextafter(2.0, 3.0)),
            event(2.0, 1.0),
            event(2.0, roll=0.3),
            event(2.0, speed=0.3),
        ):
            other = session(a, changed)
            self.assertNotEqual(base.ray_key, other.ray_key)
            self.assertNotEqual(base.beam_key, other.beam_key)
        self.assertEqual(base.metadata["Frame"], 1)
        self.assertEqual(base.metadata["Epoch"], 2.0)

    def test_request(self):
        bg = rt.KerrSchild(1.0, [0.2, 0.3, 0.1], [0.1, -0.2, 0.3])
        proj = rt.PerspectiveProjection([70.0, 50.0])
        camera = rt.Camera(
            [20.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            proj,
            [3, 3],
            True,
            2.0,
            0.0,
            1,
            200.0,
        )
        rt.beam_metadata(bg, camera, 60.0)
        state = camera.observer_state

        def select(s):
            return rt.CameraSequence(
                [event(0.0), s], proj, [3, 3], True, 200.0
            ).resolve(1)

        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "base.h5")
            _, meta = rt.trace_beams(
                bg, select(state), 60.0, frame=1, output_file_name=path
            )
            _, saved = read_beams([path], frame=1)
            self.assertEqual(saved["Epoch"], meta["Epoch"])
            plan = plan_refinement(load_beams([path], frame=1))
            self.assertGreater(plan.num_requests, 0)
            part = replace(plan, requests=plan.requests[:1])
            file = str(Path(tmp) / "request.h5")
            write_plan(part, file)
            table, live = rt.execute_beam_request(
                bg, select(state), file, [path], 60.0
            )
            self.assertEqual(live["Frame"], 1)
            npt.assert_array_equal(table["SampleId"], part.sample_ids)
            rolled = rt.ObserverState(
                state.epoch,
                state.position,
                state.four_velocity,
                state.forward,
                np.negative(state.right),
                state.up,
            )
            with self.assertRaisesRegex(Exception, "differs"):
                rt.execute_beam_request(bg, select(rolled), file, [path], 60.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
