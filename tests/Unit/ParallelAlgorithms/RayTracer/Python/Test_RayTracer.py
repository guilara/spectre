# Distributed under the MIT License.
# See LICENSE.txt for details.

import gc
import unittest

import numpy as np
import numpy.testing as npt

import spectre.RayTracer as rt
from spectre.RayTracer import (
    BeamStatus,
    Camera,
    KerrSchild,
    LightBeamStatus,
    Minkowski,
    OrthographicProjection,
    PerspectiveProjection,
    RayStatus,
    SphericalProjection,
    initialize,
    is_initialized,
    num_threads,
    trace_frame,
    trace_light_beams,
    trace_reference_beams,
)


class TestRayTracer(unittest.TestCase):
    def make_camera(self, projection):
        return Camera(
            position=[50.0, 0.0, 0.0],
            focus=[0.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=projection,
            resolution=[3, 3],
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=500.0,
        )

    def test_empty_history(self):
        camera = self.make_camera(PerspectiveProjection(opening_angle=[30, 30]))
        for count in (0, 2, 5):
            rows, statuses = trace_frame(
                Minkowski(),
                camera,
                rank=0,
                num_ranks=10,
                num_output_steps=count,
            )
            self.assertEqual(rows.shape, (0, 7))
            self.assertEqual(statuses.shape, (0,))
        with self.assertRaisesRegex(ValueError, "history"):
            trace_frame(Minkowski(), camera, num_ranks=10, num_output_steps=1)

    def test_initialize(self):
        initialize()
        self.assertTrue(is_initialized())
        threads = num_threads()
        self.assertGreaterEqual(threads, 1)
        # Repeating the call with the same number of threads or None is fine
        initialize()
        initialize(num_threads=threads)
        self.assertEqual(num_threads(), threads)
        # Kokkos can't be re-initialized with a different number of threads
        with self.assertRaisesRegex(RuntimeError, "already initialized"):
            initialize(num_threads=threads + 1)
        with self.assertRaisesRegex(ValueError, "at least 1"):
            initialize(num_threads=0)

    def test_schwarzschild_shadow(self):
        background = KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.0])
        # A camera at r = 50M sees the shadow with an angular radius of about
        # 5.8 degrees. With 3x3 pixels across a 30 degree opening angle only
        # the center pixel lies inside the shadow.
        camera = self.make_camera(PerspectiveProjection(opening_angle=[30, 30]))
        npt.assert_allclose(camera.position, [50.0, 0.0, 0.0])
        npt.assert_allclose(camera.velocity, [0.0, 0.0, 0.0])
        self.assertEqual(camera.resolution, [3, 3])
        npt.assert_allclose(camera.projection.opening_angle, [30.0, 30.0])
        ray_results, ray_statuses = trace_frame(
            background, camera, escape_radius=100.0
        )
        self.assertEqual(ray_results.shape, (9, 7))
        self.assertEqual(ray_statuses.shape, (9,))
        expected_statuses = np.full(9, int(RayStatus.Escaped))
        expected_statuses[4] = int(RayStatus.Captured)
        npt.assert_array_equal(ray_statuses, expected_statuses)
        # Escaped rays stop beyond the escape radius
        radii = np.linalg.norm(ray_results[:, :3], axis=1)
        self.assertTrue(np.all(radii[ray_statuses == RayStatus.Escaped] > 100))
        # The captured ray stops near the horizon
        self.assertLess(radii[4], 2.5)

    def make_beam_camera(self, projection, resolution, center_rays):
        return Camera(
            position=[15.0, 4.0, 3.0],
            focus=[0.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=projection,
            resolution=resolution,
            center_rays=center_rays,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=500.0,
        )

    def test_reference_beams_flat(self):
        # Static camera in flat spacetime: S^T S = I up to O(h^2)
        camera = self.make_beam_camera(
            PerspectiveProjection(opening_angle=[60, 40]),
            resolution=[5, 4],
            center_rays=True,
        )
        pixel_indices = [[0.0, 1.0], [2.0, 1.5], [4.0, 2.0], [1.25, 0.5]]
        beams = trace_reference_beams(
            Minkowski(), camera, pixel_indices, target_radius=100.0
        )
        self.assertEqual(len(beams), len(pixel_indices))
        for beam in beams:
            self.assertEqual(beam.status, BeamStatus.Valid)
            self.assertEqual(beam.ray_statuses, [RayStatus.Escaped] * 5)
            self.assertFalse(beam.screen.degenerate_pole)
            npt.assert_allclose(beam.launch_energy, 1.0)
            npt.assert_allclose(
                np.linalg.norm(beam.crossing_position), 100.0, rtol=1e-10
            )
            self.assertTrue(np.all(np.isfinite(beam.crossing_times)))
            sky_jacobian = np.array(beam.sky_jacobian)
            self.assertEqual(sky_jacobian.shape, (2, 3))
            npt.assert_allclose(
                sky_jacobian @ sky_jacobian.T, np.eye(2), atol=1e-8
            )
            # Tangents are orthonormal with c_1 x c_2 = direction
            tangents = np.array(beam.screen.tangents)
            npt.assert_allclose(
                np.cross(tangents[0], tangents[1]),
                beam.screen.direction,
                atol=1e-14,
            )
            self.assertEqual(np.array(beam.screen.pixel_jacobian).shape, (2, 2))

    def test_reference_beams_kerr(self):
        background = KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.7])
        camera = self.make_beam_camera(
            PerspectiveProjection(opening_angle=[60, 60]),
            resolution=[5, 5],
            center_rays=True,
        )
        (beam,) = trace_reference_beams(
            background,
            camera,
            [[4.0, 0.0]],
            target_radius=100.0,
            angular_step=2e-5,
            abs_tol=1e-10,
            rel_tol=1e-10,
        )
        self.assertEqual(beam.status, BeamStatus.Valid)
        # The columns are tangent to the sky sphere
        sky_jacobian = np.array(beam.sky_jacobian)
        npt.assert_allclose(
            sky_jacobian @ np.array(beam.sky_direction),
            np.zeros(2),
            atol=1e-4 * np.max(np.abs(sky_jacobian)),
        )

    def test_reference_beams_flags(self):
        camera = self.make_beam_camera(
            SphericalProjection(angular_extent=[360, 180]),
            resolution=[5, 5],
            center_rays=False,
        )
        pole, regular = trace_reference_beams(
            Minkowski(), camera, [[2.0, 0.0], [2.0, 0.5]], target_radius=100.0
        )
        self.assertEqual(pole.status, BeamStatus.DegeneratePole)
        self.assertTrue(pole.screen.degenerate_pole)
        self.assertTrue(np.all(np.isnan(pole.sky_jacobian)))
        self.assertEqual(regular.status, BeamStatus.Valid)
        # The escape radius stops rays that look away from the origin before
        # they reach a farther target, so the beam is missing
        outward_camera = Camera(
            position=[30.0, 0.0, 0.0],
            focus=[60.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=PerspectiveProjection(opening_angle=[10, 10]),
            resolution=[1, 1],
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=5000.0,
        )
        (missing,) = trace_reference_beams(
            Minkowski(),
            outward_camera,
            [[0.0, 0.0]],
            target_radius=1000.0,
            escape_radius=50.0,
        )
        self.assertEqual(missing.status, BeamStatus.Missing)
        self.assertEqual(missing.ray_statuses, [RayStatus.Escaped] * 5)
        self.assertTrue(np.all(np.isnan(missing.crossing_times)))
        orthographic = self.make_beam_camera(
            OrthographicProjection(extent=[2.0, 2.0]),
            resolution=[3, 3],
            center_rays=True,
        )
        with self.assertRaisesRegex(Exception, "no angular beam"):
            trace_reference_beams(
                Minkowski(), orthographic, [[1.0, 1.0]], target_radius=100.0
            )

    def test_light_beams_flat(self):
        # Static camera in flat spacetime: S_A is the lifted camera axis, so
        # S^T S = I
        camera = self.make_beam_camera(
            PerspectiveProjection(opening_angle=[60, 40]),
            resolution=[5, 4],
            center_rays=True,
        )
        pixel_indices = [[0.0, 1.0], [2.0, 1.5], [4.0, 2.0], [1.25, 0.5]]
        beams = trace_light_beams(
            Minkowski(),
            camera,
            pixel_indices,
            target_radius=100.0,
            abs_tol=1e-10,
            rel_tol=1e-10,
        )
        self.assertEqual(len(beams), len(pixel_indices))
        for beam in beams:
            self.assertEqual(beam.status, LightBeamStatus.Valid)
            self.assertEqual(beam.ray_status, RayStatus.Escaped)
            npt.assert_allclose(beam.launch_energy, 1.0)
            state = np.array(beam.crossing_state)
            self.assertEqual(state.shape, (7,))
            npt.assert_allclose(np.linalg.norm(state[:3]), 100.0, rtol=1e-10)
            self.assertEqual(np.array(beam.columns).shape, (2, 7))
            sphere_columns = np.array(beam.sphere_columns)
            self.assertEqual(sphere_columns.shape, (2, 7))
            # The projected columns are tangent to the target sphere
            npt.assert_allclose(
                sphere_columns[:, :3] @ state[:3], np.zeros(2), atol=1e-8
            )
            sky_jacobian = np.array(beam.sky_jacobian)
            self.assertEqual(sky_jacobian.shape, (2, 3))
            npt.assert_allclose(
                sky_jacobian @ sky_jacobian.T, np.eye(2), atol=1e-9
            )
            npt.assert_allclose(beam.null_constraint, np.zeros(2), atol=1e-12)

    def test_light_beams_kerr(self):
        # Agrees with the five-ray reference
        background = KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.7])
        camera = self.make_beam_camera(
            PerspectiveProjection(opening_angle=[60, 60]),
            resolution=[5, 5],
            center_rays=True,
        )
        tolerances = dict(abs_tol=1e-10, rel_tol=1e-10)
        (beam,) = trace_light_beams(
            background, camera, [[4.0, 0.0]], target_radius=100.0, **tolerances
        )
        (reference,) = trace_reference_beams(
            background, camera, [[4.0, 0.0]], target_radius=100.0, **tolerances
        )
        self.assertEqual(beam.status, LightBeamStatus.Valid)
        self.assertEqual(reference.status, BeamStatus.Valid)
        npt.assert_allclose(beam.launch_energy, reference.launch_energy)
        npt.assert_allclose(
            beam.sky_direction, reference.sky_direction, atol=1e-7
        )
        sky_jacobian = np.array(beam.sky_jacobian)
        reference_jacobian = np.array(reference.sky_jacobian)
        npt.assert_allclose(
            sky_jacobian,
            reference_jacobian,
            atol=1e-6 * np.max(np.abs(reference_jacobian)),
        )

    def test_light_beams_flags(self):
        camera = self.make_beam_camera(
            SphericalProjection(angular_extent=[360, 180]),
            resolution=[5, 5],
            center_rays=False,
        )
        pole, regular = trace_light_beams(
            Minkowski(), camera, [[2.0, 0.0], [2.0, 0.5]], target_radius=100.0
        )
        self.assertEqual(pole.status, LightBeamStatus.DegeneratePole)
        self.assertTrue(np.all(np.isnan(pole.sky_jacobian)))
        self.assertEqual(regular.status, LightBeamStatus.Valid)
        # The escape radius stops the central ray before a farther target
        outward_camera = Camera(
            position=[30.0, 0.0, 0.0],
            focus=[60.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=PerspectiveProjection(opening_angle=[10, 10]),
            resolution=[1, 1],
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=5000.0,
        )
        (missing,) = trace_light_beams(
            Minkowski(),
            outward_camera,
            [[0.0, 0.0]],
            target_radius=1000.0,
            escape_radius=50.0,
        )
        self.assertEqual(missing.status, LightBeamStatus.Missing)
        self.assertEqual(missing.ray_status, RayStatus.Escaped)
        self.assertTrue(np.isnan(missing.crossing_time))
        orthographic = self.make_beam_camera(
            OrthographicProjection(extent=[2.0, 2.0]),
            resolution=[3, 3],
            center_rays=True,
        )
        with self.assertRaisesRegex(Exception, "no angular beam"):
            trace_light_beams(
                Minkowski(), orthographic, [[1.0, 1.0]], target_radius=100.0
            )
        with self.assertRaisesRegex(Exception, "length scale"):
            trace_light_beams(
                Minkowski(),
                camera,
                [[2.0, 0.5]],
                target_radius=100.0,
                length_scale=0.0,
            )

    def test_orthographic_projection(self):
        background = KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.0])
        # Parallel rays with impact parameters up to 1M all fall into the hole
        camera = self.make_camera(OrthographicProjection(extent=[2.0, 2.0]))
        npt.assert_allclose(camera.projection.extent, [2.0, 2.0])
        _, ray_statuses = trace_frame(background, camera)
        npt.assert_array_equal(ray_statuses, int(RayStatus.Captured))

    def test_public_types(self):
        for name in (
            "BackgroundSpacetime RaySource Camera PerspectiveProjection "
            "SphericalProjection OrthographicProjection Minkowski KerrSchild "
            "RayStatus BeamStatus LightBeamStatus LightBeam ReferenceBeam "
            "ScreenDirection TraceSession BeamReconstruction C8 DirectionId "
            "DirectionBlock LightBlock initialize num_threads is_initialized "
            "trace_frame trace_beams trace_reference_beams trace_light_beams "
            "trace_reference_rays beam_metadata beam_cache_key "
            "read_beam_request write_beam_request execute_beam_request "
            "resolve_c8 reconstruct_c8 diffuse_skies display_diffuse"
        ).split():
            self.assertTrue(callable(getattr(rt, name)), name)
        for cls in (
            rt.BackgroundSpacetime,
            rt.RaySource,
            rt.LightBeam,
            rt.ReferenceBeam,
            rt.LightBlock,
            rt.ScreenDirection,
        ):
            with self.assertRaises(TypeError):
                cls()
        for cls, members in (
            (
                rt.RayStatus,
                "TimeLimitReached Escaped Captured OutsideBackground Failed",
            ),
            (
                rt.BeamStatus,
                "Valid DegeneratePole Missing Ambiguous Grazing NotSmooth",
            ),
            (
                rt.LightBeamStatus,
                "Valid DegeneratePole Missing Ambiguous Grazing Unavailable",
            ),
        ):
            self.assertEqual(list(cls.__members__), members.split())
            for code, name in enumerate(members.split()):
                self.assertEqual(cls(code), getattr(cls, name))
                self.assertEqual(cls(code).name, name)
                self.assertEqual(cls(code).value, code)

    def test_frame_contract(self):
        scene = rt.Camera(
            position=[0.0, 0.0, 0.0],
            focus=[1.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=rt.SphericalProjection(angular_extent=[360.0, 180.0]),
            resolution=[3, 1],
            center_rays=True,
            start_time=7.0,
            interval=0.25,
            num_frames=2,
            integration_time=4.0,
        )
        self.assertIsInstance(scene, rt.RaySource)
        self.assertIsInstance(rt.Minkowski(), rt.BackgroundSpacetime)
        self.assertTrue(scene.center_rays)
        self.assertFalse(scene.only_upper_half)
        self.assertEqual(scene.projection.angular_extent, [360.0, 180.0])
        self.assertEqual(
            (scene.start_time, scene.interval, scene.integration_time),
            (7.0, 0.25, 4.0),
        )
        with self.assertRaises(AttributeError):
            scene.interval = 0.0
        for rank in (-1, 2**80):
            with self.assertRaises(TypeError):
                rt.trace_frame(rt.Minkowski(), scene, rank=rank)
        with self.assertRaisesRegex(ValueError, "rank"):
            rt.trace_frame(rt.Minkowski(), scene, rank=2, num_ranks=2)
        rows, status = rt.trace_frame(
            background_spacetime=rt.Minkowski(),
            ray_source=scene,
            frame=1,
            rank=1,
            num_ranks=3,
            num_output_steps=3,
        )
        self.assertEqual(scene.time, 7.25)
        npt.assert_allclose(scene.four_velocity, [1, 0, 0, 0])
        npt.assert_allclose(scene.direction, [0, 1, 0, 0])
        npt.assert_allclose(scene.right, [0, 0, -1, 0])
        npt.assert_allclose(scene.up, [0, 0, 0, 1])
        self.assertEqual(rows.dtype, np.float64)
        self.assertEqual(rows.strides, (56, 8))
        self.assertEqual(status.dtype, np.int32)
        npt.assert_equal(status, [0])
        rt.trace_frame(rt.Minkowski(), scene, frame=0)
        # The middle pixel looks along +x with camera right along -y.
        (light,) = rt.trace_light_beams(
            rt.Minkowski(), scene, [[1.0, 0.0]], target_radius=2.0
        )
        (ref,) = rt.trace_reference_beams(
            rt.Minkowski(), scene, [[1.0, 0.0]], target_radius=2.0
        )
        for beam in (light, ref):
            npt.assert_allclose(
                beam.sky_direction, [1.0, 0.0, 0.0], atol=1.0e-14
            )
            npt.assert_allclose(
                beam.screen.direction, [0.0, 1.0, 0.0], atol=1.0e-14
            )
            npt.assert_allclose(
                beam.screen.pixel_jacobian,
                [[2 * np.pi / 3, 0.0], [0.0, np.pi]],
                atol=1.0e-14,
            )
        npt.assert_allclose(ref.crossing_times, [5.0] * 5, atol=1.0e-12)
        self.assertAlmostEqual(light.crossing_time, 5.0)
        npt.assert_allclose(
            np.asarray(light.columns)[:, :3],
            [[0.0, -2.0, 0.0], [0.0, 0.0, -2.0]],
            atol=1.0e-8,
        )
        del scene
        gc.collect()
        npt.assert_allclose(rows, [[4, 0, 0, -1, 0, 0, 0]], atol=1.0e-13)
        self.assertTrue(rows.flags.owndata and status.flags.owndata)


if __name__ == "__main__":
    unittest.main(verbosity=2)
