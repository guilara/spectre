# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.RayTracer import (
    Camera,
    KerrSchild,
    Minkowski,
    PerspectiveProjection,
    RayStatus,
    beam_metadata,
    initialize,
    trace_beams,
    trace_reference_beams,
    trace_reference_rays,
)

TARGET_RADIUS = 60.0
RESOLUTION = (5, 4)
OPENING_ANGLES = (50.0, 30.0)
# Parents and offsets (right, down) in output pixels, also beyond the pixel
# and the image
RAY_INDICES = np.array([0, 7, 12, 19, 19], dtype=np.uint64)
OFFSETS = np.array(
    [[0.0, 0.0], [0.3, -0.45], [-1.7, 1.2], [1.9, 1.6], [-0.125, 0.0625]]
)


def make_camera(velocity=(0.0, 0.0, 0.0)):
    return Camera(
        position=[30.0, 0.0, 0.0],
        focus=[0.0, 0.0, 0.0],
        up=[0.0, 0.0, 1.0],
        projection=PerspectiveProjection(opening_angle=list(OPENING_ANGLES)),
        resolution=list(RESOLUTION),
        center_rays=True,
        start_time=0.0,
        interval=0.0,
        num_frames=1,
        integration_time=500.0,
        velocity=list(velocity),
    )


def pixel_indices():
    """Pixel indices as `trace_beams` computes them."""
    nx = RESOLUTION[0]
    return np.stack(
        [
            (RAY_INDICES % nx).astype(float) + OFFSETS[:, 0],
            (RAY_INDICES // nx).astype(float) + OFFSETS[:, 1],
        ],
        axis=-1,
    )


def analytic_flat_directions(metadata):
    """Rest-frame launch directions nu of the perspective projection and the
    outward source directions n = -k / |k| (spatial part) with
    k = u - (nu_r e_right + nu_f e_forward + nu_u e_up) in flat spacetime,
    from the camera tetrad in the metadata."""
    index = pixel_indices()
    screen = 2.0 * (index + 0.5) / np.asarray(RESOLUTION) - 1.0
    tangent = np.tan(np.radians(OPENING_ANGLES) / 2.0)
    nu = np.stack(
        [
            screen[:, 0] * tangent[0],
            np.ones(len(index)),
            -screen[:, 1] * tangent[1],
        ],
        axis=-1,
    )
    nu /= np.linalg.norm(nu, axis=-1, keepdims=True)

    def vector(name):
        return np.array([metadata[name + c] for c in "TXYZ"])

    tetrad = np.stack(
        [vector("CameraRight"), vector("CameraForward"), vector("CameraUp")]
    )
    u = vector("CameraFourVelocity")
    k = u[np.newaxis] - nu @ tetrad
    n = -k[:, 1:] / np.linalg.norm(k[:, 1:], axis=-1, keepdims=True)
    return nu, n


class TestReferenceRays(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        initialize(num_threads=1)

    def test_flat(self):
        for velocity in [(0.0, 0.0, 0.0), (-0.5, 0.2, 0.1)]:
            with self.subTest(velocity=velocity):
                camera = make_camera(velocity)
                rays = trace_reference_rays(
                    Minkowski(),
                    camera,
                    ray_indices=RAY_INDICES,
                    pixel_offsets=OFFSETS,
                    target_radius=TARGET_RADIUS,
                )
                metadata = beam_metadata(
                    Minkowski(), camera, target_radius=TARGET_RADIUS
                )
                nu, n = analytic_flat_directions(metadata)
                npt.assert_array_equal(
                    rays["RayStatus"], int(RayStatus.Escaped)
                )
                self.assertTrue(np.all(rays["Crossed"]))
                self.assertFalse(np.any(rays["DegeneratePole"]))
                # The launch is the camera's continuous projection
                npt.assert_allclose(
                    rays["LaunchDirection"], nu, rtol=0.0, atol=1e-14
                )
                # Straight lines: the integration is exact up to roundoff
                npt.assert_allclose(
                    rays["SkyDirection"], n, rtol=0.0, atol=1e-12
                )
                npt.assert_allclose(
                    np.linalg.norm(rays["State"][:, :3], axis=-1),
                    TARGET_RADIUS,
                    rtol=1e-10,
                )
                # Same launch as a beam sample with the same offset
                beams, _ = trace_beams(
                    Minkowski(),
                    camera,
                    target_radius=TARGET_RADIUS,
                    ray_indices=RAY_INDICES[:4],
                    pixel_offsets=OFFSETS[:4],
                )
                npt.assert_array_equal(
                    beams["LaunchDirection"], rays["LaunchDirection"][:4]
                )
                npt.assert_allclose(
                    beams["SkyDirection"],
                    rays["SkyDirection"][:4],
                    rtol=0.0,
                    atol=1e-12,
                )

    def test_kerr_matches_direct_integrations(self):
        background = KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5])
        camera = make_camera()
        rays = trace_reference_rays(
            background,
            camera,
            ray_indices=RAY_INDICES,
            pixel_offsets=OFFSETS,
            target_radius=TARGET_RADIUS,
        )
        # The central ray of a five-ray reference beam is an individual
        # 'integrate_ray' solve with the same launch and options
        beams = trace_reference_beams(
            background,
            camera,
            pixel_indices=pixel_indices().tolist(),
            target_radius=TARGET_RADIUS,
        )
        for row, beam in enumerate(beams):
            self.assertEqual(
                int(rays["RayStatus"][row]), int(beam.ray_statuses[0])
            )
            npt.assert_array_equal(
                rays["LaunchDirection"][row], beam.screen.direction
            )
            if rays["Crossed"][row]:
                npt.assert_allclose(
                    rays["SkyDirection"][row],
                    beam.sky_direction,
                    rtol=0.0,
                    atol=1e-13,
                )
                self.assertAlmostEqual(
                    rays["Time"][row], beam.crossing_times[0], delta=1e-10
                )
            else:
                self.assertTrue(np.isnan(rays["Time"][row]))
                self.assertTrue(np.all(np.isnan(rays["SkyDirection"][row])))

    def test_rejects_bad_input(self):
        with self.assertRaisesRegex(ValueError, "pixel_offsets"):
            trace_reference_rays(
                Minkowski(),
                make_camera(),
                ray_indices=np.array([0, 1], dtype=np.uint64),
                pixel_offsets=np.zeros((1, 2)),
                target_radius=TARGET_RADIUS,
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
