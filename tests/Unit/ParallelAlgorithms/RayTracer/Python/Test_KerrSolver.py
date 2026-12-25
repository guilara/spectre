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
