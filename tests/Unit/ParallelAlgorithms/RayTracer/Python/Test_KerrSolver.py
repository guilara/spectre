# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from pathlib import Path

import numpy as np
import numpy.testing as npt

import spectre.RayTracer as rt
from spectre.RayTracer.ReadBeams import (
    cache_key,
    cache_reusable,
    fingerprint,
    read_beams,
)


class TestKerrSolver(unittest.TestCase):
    def setUp(self):
        self.bg = rt.KerrSchild(1.0, [0.2, 0.3, 0.1], [0.1, -0.2, 0.3])
        self.camera = rt.Camera(
            [20.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            rt.PerspectiveProjection([70.0, 50.0]),
            [3, 3],
            True,
            0.0,
            0.0,
            1,
            200.0,
        )
        self.args = (self.bg, self.camera)
        self.physical = rt.PhysicalErrorControl(
            angular_tolerances=[1.0e-8, 2.0e-8]
        )
        self.solver = rt.SolverOptions(rt.RayBackend.CompactKerr, self.physical)
        self.settings = dict(abs_tol=1.0e-11, rel_tol=2.0e-11)

    def test_camera_inputs(self):
        for axis in (0, 1):
            for projection, message in (
                (rt.PerspectiveProjection, "opening angles"),
                (rt.OrthographicProjection, "extents"),
            ):
                for value in (0.0, -1.0, np.nan, np.inf, -np.inf, 180.0, 181.0):
                    pair = [50.0, 30.0]
                    pair[axis] = value
                    if projection is rt.OrthographicProjection and value in (
                        180.0,
                        181.0,
                    ):
                        npt.assert_array_equal(projection(pair).extent, pair)
                    else:
                        with self.assertRaisesRegex(
                            (ValueError, RuntimeError), message
                        ):
                            projection(pair)
            angles = [1.0e-12, np.nextafter(180.0, 0.0)]
            if axis:
                angles.reverse()
            npt.assert_array_equal(
                rt.PerspectiveProjection(angles).opening_angle, angles
            )

        def scene(projection):
            return rt.Camera(
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                projection,
                [3, 1],
                True,
                0.0,
                0.0,
                1,
                0.1,
                False,
                [0.6, 0.0, 0.0],
            )

        flat = rt.Minkowski()
        for projection in (
            rt.SphericalProjection([360.0, 180.0]),
            rt.OrthographicProjection([2.0, 1.0]),
        ):
            camera = scene(projection)
            rows, status = rt.trace_frame(flat, camera, max_redshift=0.0)
            npt.assert_array_equal(rows[:, 6], 0.0)
            npt.assert_array_equal(status, int(rt.RayStatus.TimeLimitReached))
            _, status = rt.trace_frame(flat, camera, max_redshift=-0.1)
            npt.assert_array_equal(status, int(rt.RayStatus.Captured))

        screen = scene(rt.OrthographicProjection([2.0, 1.0]))
        for call, args in (
            (rt.TraceSession, ()),
            (rt.trace_beams, ()),
            (rt.trace_reference_rays, ([0], [[0.0, 0.0]])),
        ):
            with self.assertRaisesRegex(
                (ValueError, RuntimeError),
                "projection|[Oo]rthographic|angular beam",
            ):
                call(flat, screen, *args, 60.0)

    def test_observer_state(self):
        event = rt.ObserverState
        make = rt.Camera.from_observer
        x = np.zeros(3)
        legs = np.eye(4)[[0, 1, 3, 2]]
        legs[3] *= -1.0
        state = event(2.0, x, *legs)
        x[0] = 1.0
        legs[:] = 0.0
        self.assertEqual(state.position, [0.0, 0.0, 0.0])
        self.assertEqual(state.right, [0.0, 0.0, -1.0, 0.0])
        for wrong in (np.zeros(3), np.eye(4), np.ones((4, 1))):
            with self.assertRaises(TypeError):
                event(2.0, x, wrong, *legs[1:])
        with self.assertRaises(TypeError):
            event(2.0, np.ones(4), *legs)
        args = (rt.PerspectiveProjection([60.0, 40.0]), [3, 3], True, 30.0)
        camera = make(state, *args, start_time=1.0, interval=0.5, num_frames=3)
        flat = rt.Minkowski()
        with self.assertRaises(RuntimeError):
            _ = camera.observer_state
        with self.assertRaisesRegex(ValueError, "epoch"):
            rt.trace_frame(flat, camera, frame=1)
        with self.assertRaisesRegex(ValueError, "epoch"):
            rt.trace_frame(
                flat, make(state, *args, start_time=np.nextafter(2.0, 3.0))
            )
        rows, _ = rt.trace_frame(flat, camera, frame=2, rank=0, num_ranks=10)
        self.assertEqual(rows.shape, (0, 7))
        self.assertEqual(camera.observer_state.forward, state.forward)
        self.assertEqual(camera.time, 2.0)

        def session(s):
            return rt.TraceSession(
                flat, make(s, *args), 20.0, length_scale=20.0
            )

        u, f, h, r = state.four_velocity, state.forward, state.up, state.right
        base = session(state)
        for other in (
            event(2.0, x, u, f, h, r),
            event(3.0, state.position, u, f, h, r),
            event(2.0, state.position, u, f, np.negative(r), h),
            event(
                2.0,
                state.position,
                [1.25, 0.75, 0.0, 0.0],
                [0.75, 1.25, 0.0, 0.0],
                h,
                r,
            ),
        ):
            changed = session(other)
            self.assertNotEqual(changed.ray_key, base.ray_key)
            self.assertNotEqual(changed.beam_key, base.beam_key)
        with self.assertRaisesRegex(ValueError, "handedness"):
            session(event(2.0, x, u, f, h, np.negative(r)))
        with self.assertRaisesRegex(ValueError, "finite"):
            make(event(np.nan, x, u, f, h, r), *args)

        screen = make(
            state, rt.OrthographicProjection([2.0, 3.0]), [3, 3], True, 1.0
        )
        with self.assertRaisesRegex(ValueError, "no angular beam"):
            rt.trace_beams(flat, screen, 20.0, rank=0, num_ranks=10)
        for call, extra in (
            (rt.TraceSession, ()),
            (rt.trace_beams, ()),
            (rt.trace_reference_rays, ([0], [[0.0, 0.0]])),
            (rt.trace_light_beams, ([[0.0, 0.0]],)),
            (rt.trace_reference_beams, ([[0.0, 0.0]],)),
        ):
            with self.assertRaisesRegex(
                (RuntimeError, ValueError),
                "projection|[Oo]rthographic|angular beam",
            ):
                call(flat, screen, *extra, 20.0)

    def test_observer_beams(self):
        for projection in (
            self.camera.projection,
            rt.SphericalProjection([360.0, 180.0]),
        ):
            original = rt.Camera(
                [20.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 0.6, 0.8],
                projection,
                [3, 3],
                True,
                2.0,
                0.0,
                1,
                200.0,
                False,
                [0.05, 0.08, 0.0],
            )
            rows, reasons = rt.trace_frame(self.bg, original)
            supplied = rt.Camera.from_observer(
                original.observer_state, projection, [3, 3], True, 200.0
            )
            copy, status = rt.trace_frame(self.bg, supplied)
            npt.assert_array_equal(rows, copy)
            npt.assert_array_equal(reasons, status)
            results = []
            for camera in (original, supplied):
                sample = (np.array([0], dtype=np.uintp), np.array([[0.1, 0.2]]))
                rays = rt.trace_reference_rays(self.bg, camera, *sample, 60.0)
                live = rt.TraceSession(self.bg, camera, 60.0)
                beams = live.trace_beams(*sample, np.array([7], dtype=np.uintp))
                self.assertTrue(beams["BeamValid"][0])
                npt.assert_array_equal(
                    rays["LaunchEnergy"], beams["LaunchEnergy"]
                )
                results.append((rays, beams))
            for old, new in zip(*results):
                for key in old:
                    npt.assert_array_equal(old[key], new[key])

    def test_capabilities(self):
        method = rt.KerrBeamMethod
        self.assertEqual(self.solver.beam_method, method.DirectionalAD)
        self.assertTrue(rt.kerr_beam_method_available(method.Internal))
        self.assertEqual(
            rt.kerr_beam_method_available(method.DirectionalAD),
            rt.compact_beams_available,
        )
        with self.assertRaises(TypeError):
            rt.kerr_beam_method_available(None)
        expected = rt.trace_frame(*self.args, solver=self.solver)
        for choice in (method.Internal, method.DirectionalAD):
            solver = rt.SolverOptions(
                rt.RayBackend.CompactKerr, self.physical, choice
            )
            ordinary = rt.trace_frame(*self.args, solver=solver)
            for a, b in zip(expected, ordinary):
                npt.assert_array_equal(a, b)
            if rt.kerr_beam_method_available(choice):
                session = rt.TraceSession(*self.args, 60.0, solver=solver)
                self.assertEqual(
                    session.metadata["DerivativeMethod"],
                    (
                        "InternalF1"
                        if choice == method.Internal
                        else "DirectionalAD"
                    ),
                )
            else:
                with self.assertRaisesRegex(ValueError, "AUTODIFF"):
                    rt.TraceSession(*self.args, 60.0, solver=solver)
                with self.assertRaisesRegex(ValueError, "AUTODIFF"):
                    rt.trace_beams(*self.args, 60.0, solver=solver)

    def test_ordinary(self):
        self.assertEqual(self.solver.backend, rt.RayBackend.CompactKerr)
        self.assertIsNone(self.solver.physical.length)
        self.assertEqual(self.physical.angular_tolerances, [1.0e-8, 2.0e-8])
        a = rt.trace_frame(*self.args, 0, 0, 1)
        b = rt.trace_frame(*self.args, solver=rt.SolverOptions())
        for x, y in zip(a, b):
            npt.assert_array_equal(x, y)
        for solver in [
            self.solver,
            rt.SolverOptions(rt.RayBackend.CompactKerr),
        ]:
            x = rt.trace_reference_rays(
                *self.args,
                [0],
                [[0.1, 0.2]],
                60.0,
                solver=solver,
                **self.settings,
            )
            y = rt.trace_reference_rays(
                *self.args, [0], [[0.1, 0.2]], 60.0, **self.settings
            )
            npt.assert_allclose(
                x["State"], y["State"], atol=1.0e-8, rtol=1.0e-8
            )
            self.assertTrue(x["Crossed"][0])
        rt.trace_reference_beams(
            *self.args, [[0.0, 0.0]], 60.0, solver=self.solver, **self.settings
        )
        rt.trace_frame(*self.args, solver=self.solver, **self.settings)
        with self.assertRaises(ValueError):
            rt.trace_frame(rt.Minkowski(), self.camera, solver=self.solver)
        with self.assertRaises(ValueError):
            rt.beam_metadata(
                *self.args,
                60.0,
                solver=rt.SolverOptions(physical=rt.PhysicalErrorControl(-1.0)),
            )

    def test_internal(self):
        method = rt.KerrBeamMethod.Internal
        solver = rt.SolverOptions(
            rt.RayBackend.CompactKerr, self.physical, method
        )
        self.assertEqual(solver.beam_method, method)
        opts = dict(solver=solver, **self.settings)
        with self.assertRaises(ValueError):
            rt.beam_metadata(
                *self.args, 60.0, solver=rt.SolverOptions(beam_method=method)
            )
        a = rt.TraceSession(*self.args, 60.0, **opts)
        samples = (
            np.array([0, 8], dtype=np.uintp),
            np.array([[0.0, 0.0], [-0.1, 0.1]]),
            np.array([2, 4], dtype=np.uintp),
        )
        live = a.trace_beams(*samples)
        self.assertTrue(np.all(live["BeamValid"]))
        for col in range(2):
            self.assertTrue(
                np.all(
                    np.linalg.norm(live["SkyJacobian"][:, :, col], axis=1) > 0.0
                )
            )
        meta = a.metadata
        self.assertEqual(meta["DerivativeMethod"], "InternalF1")
        self.assertTrue(cache_reusable(meta))
        if rt.compact_beams_available:
            b = rt.TraceSession(
                *self.args, 60.0, solver=self.solver, **self.settings
            )
            self.assertEqual(a.ray_key, b.ray_key)
            self.assertNotEqual(a.beam_key, b.beam_key)
            other = b.trace_beams(*samples)
            npt.assert_allclose(
                live["SkyJacobian"],
                other["SkyJacobian"],
                atol=2.0e-8,
                rtol=2.0e-8,
            )
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for rank in range(3):
                path = str(Path(tmp) / f"rank{rank}.h5")
                paths.append(path)
                rt.trace_beams(
                    *self.args,
                    60.0,
                    rank=rank,
                    num_ranks=3,
                    ray_indices=samples[0],
                    pixel_offsets=samples[1],
                    sample_ids=samples[2],
                    output_file_name=path,
                    **opts,
                )
            saved, m = read_beams(paths[::-1])
            self.assertEqual(cache_key(m), cache_key(meta))
            again = a.trace_beams(*samples)
            for key in live:
                npt.assert_array_equal(live[key], saved[key])
                npt.assert_array_equal(live[key], again[key])

    def test_request(self):
        from dataclasses import replace

        from spectre.Visualization.BeamRefinement import (
            load_beams,
            plan_refinement,
            write_plan,
        )

        solver = (
            self.solver
            if rt.compact_beams_available
            else rt.SolverOptions(physical=self.physical)
        )
        opts = dict(solver=solver, **self.settings)
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "base.h5")
            rt.trace_beams(*self.args, 60.0, output_file_name=path, **opts)
            plan = plan_refinement(load_beams([path]))
            self.assertGreater(plan.num_requests, 0)
            for count in (0, 1):
                p = replace(plan, requests=plan.requests[:count])
                file = str(Path(tmp) / f"request{count}.h5")
                write_plan(p, file)
                args = (*self.args, file, [path], 60.0)
                with self.assertRaisesRegex(Exception, "differs"):
                    rt.execute_beam_request(*args)
                table, _ = rt.execute_beam_request(*args, **opts)
                npt.assert_array_equal(table["SampleId"], p.sample_ids)
                s = self.camera.observer_state

                def supplied(state):
                    return rt.Camera.from_observer(
                        state, self.camera.projection, [3, 3], True, 200.0
                    )

                same, _ = rt.execute_beam_request(
                    self.bg, supplied(s), file, [path], 60.0, **opts
                )
                for key in table:
                    npt.assert_array_equal(same[key], table[key])
                rolled = rt.ObserverState(
                    s.epoch,
                    s.position,
                    s.four_velocity,
                    s.forward,
                    np.negative(s.right),
                    s.up,
                )
                with self.assertRaisesRegex(Exception, "differs"):
                    rt.execute_beam_request(
                        self.bg, supplied(rolled), file, [path], 60.0, **opts
                    )

    def test_identity(self):
        if rt.compact_beams_available:
            solver = rt.SolverOptions(rt.RayBackend.CompactKerr)
            meta = rt.beam_metadata(*self.args, 60.0, solver=solver)
            self.assertTrue(cache_reusable(meta))
            for key, value in [
                ("AngularAbsTol", 2.0),
                ("Startup", "LengthScaled/v1"),
                ("BackgroundBoostZ", 0.1),
                ("PhysicalLength", np.inf),
            ]:
                bad = dict(meta)
                bad.pop("CacheKey", None)
                bad[key] = value
                self.assertFalse(cache_reusable(bad))
        else:
            # The full tensor bindings are available in the AD-off build.
            import importlib.util

            if importlib.util.find_spec(
                "spectre.DataStructures.Tensor._Pybindings"
            ):
                rt.trace_frame(*self.args)
                for name in (
                    "position",
                    "direction",
                    "right",
                    "up",
                    "four_velocity",
                ):
                    self.assertIsNotNone(getattr(self.camera, name))

    def test_beams(self):
        if not rt.compact_beams_available:
            for f in (rt.beam_metadata, rt.trace_beams, rt.TraceSession):
                with self.assertRaisesRegex(ValueError, "AUTODIFF"):
                    f(*self.args, 60.0, solver=self.solver)
        solver = (
            self.solver
            if rt.compact_beams_available
            else rt.SolverOptions(physical=self.physical)
        )
        kw = dict(solver=solver, **self.settings)
        self.assertTrue(
            rt.trace_light_beams(*self.args, [[0.0, 0.0]], 60.0, **kw)[
                0
            ].crossing_time
            < 0
        )
        a = rt.TraceSession(*self.args, 60.0, **kw)
        b = rt.TraceSession(
            *self.args,
            60.0,
            solver=rt.SolverOptions(solver.backend, rt.PhysicalErrorControl()),
            **self.settings,
        )
        self.assertEqual(a.ray_key, b.ray_key)
        self.assertNotEqual(a.beam_key, b.beam_key)
        args = (
            np.array([0, 8], dtype=np.uintp),
            np.array([[0.0, 0.0], [-0.1, 0.1]]),
            np.array([3, 1], dtype=np.uintp),
        )
        original = a.trace_beams(*args)
        b.trace_rays(*args)
        b.trace_beams(*args)
        again = a.trace_beams(*args)
        expected = rt.beam_metadata(*self.args, 60.0, **kw)
        self.assertTrue(cache_reusable(expected))
        self.assertEqual(expected["PhysicalLength"], 1.0)
        self.assertEqual(expected["AngularRelTol"], 2.0e-8)
        self.assertNotEqual(
            fingerprint(expected),
            fingerprint(rt.beam_metadata(*self.args, 60.0)),
        )
        for key in [
            "Solver",
            "RateBackend",
            "DerivativeMethod",
            "Startup",
            "AngularAbsTol",
            "AngularRelTol",
            "PhysicalLength",
            "ErrorNorm",
        ]:
            bad = expected.copy()
            del bad[key]
            self.assertFalse(cache_reusable(bad))
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "beams.h5")
            live, meta = rt.trace_beams(
                *self.args,
                60.0,
                ray_indices=args[0],
                pixel_offsets=args[1],
                sample_ids=args[2],
                output_file_name=path,
                **kw,
            )
            saved, sm = read_beams([path])
            self.assertEqual(cache_key(sm), cache_key(expected))
            for key in live:
                npt.assert_array_equal(saved[key], live[key])
                npt.assert_array_equal(again[key], original[key])
                npt.assert_array_equal(original[key], live[key])


if __name__ == "__main__":
    unittest.main()
