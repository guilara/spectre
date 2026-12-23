# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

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


if __name__ == "__main__":
    unittest.main(verbosity=2)
