# Distributed under the MIT License.
# See LICENSE.txt for details.

import logging
import os
import shutil
import unittest

import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
from spectre.Informer import unit_test_build_path
from spectre.Visualization.RenderBlackHole import (
    CameraSetup,
    downsample,
    render_black_hole,
    render_black_hole_command,
    render_flat,
    render_sky_map,
    sky_colors,
)


class TestRenderBlackHole(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Kokkos runs on a fixed number of threads per process, so all tests
        # (including the CLI) use the same number
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/RenderBlackHole"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def test_flat_space_view_directions(self):
        for inclination in [90.0, 30.0]:
            perspective = CameraSetup(
                distance=50.0,
                inclination=inclination,
                resolution=(5, 3),
                fov=60.0,
            )
            spherical = CameraSetup(
                distance=50.0,
                inclination=inclination,
                resolution=(5, 3),
                projection="spherical",
            )
            for camera in [perspective, spherical]:
                _, direction, up, right = camera.geometry()
                npt.assert_allclose(np.cross(direction, up), right)
                nu = camera.flat_space_view_directions()
                self.assertEqual(nu.shape, (15, 3))
                npt.assert_allclose(np.linalg.norm(nu, axis=1), 1.0)
                # The central ray looks at the black hole
                npt.assert_allclose(nu[7], direction, atol=1e-14)
            # Perspective: the screen is linear in the tangent of the angle
            xi, eta = perspective.screen_coordinates()
            tan_half_fov = np.tan(
                np.radians(perspective.opening_angles()) / 2.0
            )
            _, direction, _, _ = perspective.geometry()
            npt.assert_allclose(
                perspective.flat_space_view_directions() @ direction,
                1.0
                / np.sqrt(
                    1.0
                    + (xi * tan_half_fov[0]) ** 2
                    + (eta * tan_half_fov[1]) ** 2
                ),
            )
        # Square pixels: the vertical field of view follows the aspect ratio
        camera = CameraSetup(distance=50.0, inclination=90.0, resolution=(4, 2))
        fov_x, fov_y = camera.opening_angles()
        self.assertAlmostEqual(
            np.tan(np.radians(fov_y) / 2.0),
            np.tan(np.radians(fov_x) / 2.0) / 2.0,
        )
        # Spherical, full sky, edge-on: the camera's latitude and longitude
        # are the polar angle and azimuth, theta = 90 - beta, phi = 180 - lam
        camera = CameraSetup(
            distance=50.0,
            inclination=90.0,
            resolution=(36, 18),
            projection="spherical",
        )
        nu = camera.flat_space_view_directions()
        xi, eta = camera.screen_coordinates()
        lam, beta = 180.0 * xi, -90.0 * eta
        npt.assert_allclose(np.degrees(np.arccos(nu[:, 2])), 90.0 - beta)
        npt.assert_allclose(
            np.degrees(np.arctan2(nu[:, 1], nu[:, 0])) % 360.0,
            (180.0 - lam) % 360.0,
        )

    def test_sky_and_images(self):
        sky_map = render_sky_map(width=64)
        self.assertEqual(sky_map.shape, (32, 64, 3))
        self.assertTrue(np.all((sky_map >= 0.0) & (sky_map <= 1.0)))
        # Only the direction matters
        directions = np.random.uniform(-1.0, 1.0, size=(100, 3))
        npt.assert_allclose(
            sky_colors(directions), sky_colors(3.0 * directions)
        )
        camera = CameraSetup(distance=50.0, inclination=60.0, resolution=(8, 6))
        self.assertEqual(render_flat(camera).shape, (6, 8, 3))
        # Downsampling averages blocks
        image = np.random.uniform(size=(6, 8, 3))
        coarse = downsample(image, 2)
        self.assertEqual(coarse.shape, (3, 4, 3))
        npt.assert_allclose(coarse[1, 2], np.mean(image[2:4, 4:6], axis=(0, 1)))
        npt.assert_allclose(np.mean(coarse), np.mean(image))

    def test_negligible_mass(self):
        # Without a black hole the escaped rays travel along the view direction
        for projection in ["perspective", "spherical"]:
            camera = CameraSetup(
                distance=50.0,
                inclination=60.0,
                resolution=(6, 4),
                projection=projection,
            )
            output = render_black_hole(
                mass=1e-10, spin=0.0, camera=camera, num_threads=1
            )
            npt.assert_array_equal(
                output["statuses"], int(ray_tracer.RayStatus.Escaped)
            )
            pi = output["results"][:, 3:6]
            npt.assert_allclose(
                -pi / np.linalg.norm(pi, axis=1)[:, None],
                camera.flat_space_view_directions(),
                atol=1e-5,
            )

    def test_schwarzschild_shadow(self):
        # A static observer at radius r sees the shadow of a Schwarzschild
        # black hole with angular radius
        # sin(alpha) = sqrt(27) M / r sqrt(1 - 2M / r).
        # We measure the radius of the disk (perspective) or spherical cap
        # (spherical) with the same area or solid angle as the captured rays,
        # which is exact for a circular shadow and independent of the map
        # distortion, and require agreement within one pixel. The shadow must
        # also be symmetric under left-right and up-down flips.
        mass = 1.0
        for camera in [
            CameraSetup(distance=50.0, inclination=90.0, resolution=(24, 24)),
            CameraSetup(
                distance=10.0,
                inclination=90.0,
                resolution=(48, 24),
                projection="spherical",
            ),
        ]:
            with self.subTest(projection=camera.projection):
                statuses = render_black_hole(
                    mass=mass, spin=0.0, camera=camera, escape_radius=60.0
                )["statuses"]
                nx, ny = camera.resolution
                r = camera.distance / mass
                expected = np.arcsin(np.sqrt(27.0) / r * np.sqrt(1.0 - 2.0 / r))
                captured = statuses == int(ray_tracer.RayStatus.Captured)
                if camera.projection == "spherical":
                    # A ray at latitude beta covers a solid angle
                    # cos(beta) dlam dbeta. A cap of radius a has
                    # 2 pi (1 - cos a).
                    dlam, dbeta = np.radians(camera.angular_extent) / [nx, ny]
                    _, eta = camera.screen_coordinates()
                    beta = -eta * np.radians(camera.angular_extent[1]) / 2.0
                    solid_angle = np.sum(np.cos(beta[captured])) * dlam * dbeta
                    measured = np.arccos(1.0 - solid_angle / (2.0 * np.pi))
                    pixel_angle = max(dlam, dbeta)
                else:
                    # The perspective camera maps tan(angle) linearly onto the
                    # screen
                    tan_per_pixel = 2.0 * np.tan(np.radians(camera.fov) / 2.0)
                    tan_per_pixel /= nx
                    measured = np.arctan(
                        np.sqrt(np.sum(captured) / np.pi) * tan_per_pixel
                    )
                    pixel_angle = np.arctan(tan_per_pixel)
                self.assertLess(abs(measured - expected), pixel_angle)
                mask = captured.reshape(ny, nx)
                npt.assert_array_equal(mask, mask[::-1, :])
                npt.assert_array_equal(mask, mask[:, ::-1])

    def test_cli(self):
        runner = CliRunner()
        output_prefix = os.path.join(self.test_dir, "BlackHole")
        args = [
            "--spin",
            "0.5",
            "--resolution",
            "8",
            "6",
            "-K",
            "2",
            "--num-threads",
            "1",
            "-o",
            output_prefix,
        ]
        result = runner.invoke(
            render_black_hole_command, args, catch_exceptions=False
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        for suffix in [".png", "_flat.png", "_sky.png", ".h5"]:
            self.assertTrue(os.path.exists(output_prefix + suffix), suffix)
        # Don't overwrite the H5 file unless forced
        result = runner.invoke(render_black_hole_command, args)
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("--force", result.output)
        result = runner.invoke(
            render_black_hole_command,
            args + ["--force", "--projection", "spherical"],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        # Invalid options
        result = runner.invoke(
            render_black_hole_command, args + ["--escape-radius", "10"]
        )
        self.assertNotEqual(result.exit_code, 0)
        result = runner.invoke(
            render_black_hole_command, args + ["--angular-extent", "400", "90"]
        )
        self.assertNotEqual(result.exit_code, 0)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main(verbosity=2)
