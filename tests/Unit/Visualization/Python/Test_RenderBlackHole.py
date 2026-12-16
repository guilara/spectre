# Distributed under the MIT License.
# See LICENSE.txt for details.

import logging
import os
import shutil
import unittest
from dataclasses import replace

import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
from spectre.Informer import unit_test_build_path
from spectre.Visualization.RenderBlackHole import (
    CameraSetup,
    downsample,
    equatorial_orbit_velocity,
    render_black_hole,
    render_black_hole_command,
    render_flat,
    render_sky_map,
    sky_colors,
    zamo_velocity,
)


def kerr_schild_spacetime_metric(mass, spin, position):
    """Spacetime metric g_ab = eta_ab + 2 H l_a l_b of
    `gr::Solutions::KerrSchild` with spin chi along z, at the Cartesian
    position (x, y, z)."""
    a = spin * mass
    x, y, z = position
    radius_squared = x**2 + y**2 + z**2
    r_squared = 0.5 * (radius_squared - a**2) + np.sqrt(
        0.25 * (radius_squared - a**2) ** 2 + a**2 * z**2
    )
    r = np.sqrt(r_squared)
    h = mass * r**3 / (r**4 + a**2 * z**2)
    l = np.array(
        [
            1.0,
            (r * x + a * y) / (r_squared + a**2),
            (r * y - a * x) / (r_squared + a**2),
            z / r,
        ]
    )
    return np.diag([-1.0, 1.0, 1.0, 1.0]) + 2.0 * h * np.outer(l, l)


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

    def test_geometry(self):
        for spin_parameter in [0.0, 0.7, 0.999]:
            for inclination in [0.0, 30.0, 90.0, 135.0]:
                camera = CameraSetup(
                    distance=5.0,
                    inclination=inclination,
                    resolution=(4, 4),
                    spin_parameter=spin_parameter,
                )
                position, direction, up, right = camera.geometry()
                # Recover the Boyer-Lindquist radius from the Cartesian
                # Kerr-Schild position
                rho_squared = np.dot(position, position)
                a_squared = spin_parameter**2
                r = np.sqrt(
                    0.5 * (rho_squared - a_squared)
                    + np.sqrt(
                        0.25 * (rho_squared - a_squared) ** 2
                        + a_squared * position[2] ** 2
                    )
                )
                npt.assert_allclose(r, 5.0)
                npt.assert_allclose(
                    position[2] / r,
                    np.cos(np.radians(inclination)),
                    atol=1e-14,
                )
                npt.assert_allclose(position[1], 0.0)
                npt.assert_allclose(
                    direction, -position / np.linalg.norm(position)
                )
                npt.assert_allclose(np.linalg.norm(up), 1.0)
                npt.assert_allclose(np.dot(up, direction), 0.0, atol=1e-14)
                self.assertGreaterEqual(up[2], 0.0)
                npt.assert_allclose(right, np.cross(direction, up))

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

    def test_moving_camera(self):
        # A camera moving toward the black hole with speed v sees the sky
        # aberrated forward. A ray seen at the angle theta' from the viewing
        # direction comes from the angle theta in the coordinate frame, with
        # cos(theta) = (cos(theta') - v) / (1 - v cos(theta')).
        speed = 0.6
        for projection in ["perspective", "spherical"]:
            static = CameraSetup(
                distance=50.0,
                inclination=90.0,
                resolution=(7, 5),
                projection=projection,
                fov=120.0,
            )
            moving = replace(static, velocity=(-speed, 0.0, 0.0))
            _, direction, up, right = static.geometry()
            # Static: the sky direction is the camera-frame direction
            components = static.camera_frame_directions()
            npt.assert_allclose(np.linalg.norm(components, axis=1), 1.0)
            npt.assert_allclose(
                static.flat_space_view_directions(),
                components[:, 0:1] * direction
                + components[:, 1:2] * right
                + components[:, 2:3] * up,
                atol=1e-14,
            )
            # Moving: the tetrad is boosted along the viewing direction
            four_velocity, *_ = moving.flat_space_tetrad()
            npt.assert_allclose(four_velocity, [1.25, -0.75, 0.0, 0.0])
            nu = moving.flat_space_view_directions()
            npt.assert_allclose(np.linalg.norm(nu, axis=1), 1.0)
            cos_camera = components[:, 0]
            npt.assert_allclose(
                nu @ direction,
                (cos_camera - speed) / (1.0 - speed * cos_camera),
                atol=1e-14,
            )
            # The azimuth around the viewing direction is unchanged (it is
            # undefined for rays along the viewing direction)
            off_axis = np.hypot(components[:, 1], components[:, 2]) > 1e-8
            npt.assert_allclose(
                np.arctan2(nu @ up, nu @ right)[off_axis],
                np.arctan2(components[:, 2], components[:, 1])[off_axis],
                atol=1e-12,
            )

    def test_zamo_velocity(self):
        mass = 1.3
        rng = np.random.default_rng(seed=0)
        for spin in [0.0, 0.7, -0.5, 0.99]:
            a = spin * mass
            horizon_radius = mass + np.sqrt(mass**2 - a**2)
            for _ in range(20):
                # Random Boyer-Lindquist position outside the horizon, also in
                # the ergoregion. In Kerr-Schild coordinates
                # x^2 + y^2 = (r^2 + a^2) sin^2(theta) and z = r cos(theta).
                r = horizon_radius * rng.uniform(1.01, 40.0)
                theta = rng.uniform(0.0, np.pi)
                azimuth = rng.uniform(0.0, 2.0 * np.pi)
                position = np.array(
                    [
                        np.sqrt(r**2 + a**2) * np.sin(theta) * np.cos(azimuth),
                        np.sqrt(r**2 + a**2) * np.sin(theta) * np.sin(azimuth),
                        r * np.cos(theta),
                    ]
                )
                with self.subTest(spin=spin, position=position):
                    four_velocity = np.array(
                        [1.0, *zamo_velocity(mass, spin, position)]
                    )
                    metric = kerr_schild_spacetime_metric(mass, spin, position)
                    lowered = metric @ four_velocity
                    norm_squared = four_velocity @ lowered
                    # Timelike, also in the ergoregion
                    self.assertLess(norm_squared, 0.0)
                    # Zero angular momentum: u_phi = u_a (d_phi)^a = 0 with
                    # d_phi = (0, -y, x, 0)
                    axial = np.array([0.0, -position[1], position[0], 0.0])
                    self.assertAlmostEqual(
                        lowered @ axial / np.sqrt(-norm_squared),
                        0.0,
                        delta=1e-12 * r,
                    )
                    # Relative to the Kerr-Schild normal observer,
                    # n_a = (-alpha_KS, 0, 0, 0), the ZAMO is boosted radially
                    # with Lorentz factor alpha_KS / alpha_BL, where
                    # alpha_KS^2 = 1 / (1 + 2 H) and
                    # alpha_BL^2 = Sigma Delta / A.
                    sigma = r**2 + a**2 * np.cos(theta) ** 2
                    delta = r**2 - 2.0 * mass * r + a**2
                    big_a = (r**2 + a**2) ** 2 - a**2 * delta * np.sin(
                        theta
                    ) ** 2
                    alpha_ks = 1.0 / np.sqrt(1.0 + 2.0 * mass * r / sigma)
                    alpha_bl = np.sqrt(sigma * delta / big_a)
                    lorentz_factor = alpha_ks / np.sqrt(-norm_squared)
                    self.assertAlmostEqual(
                        lorentz_factor / (alpha_ks / alpha_bl), 1.0, places=12
                    )
        # Schwarzschild: the static observer
        self.assertEqual(
            zamo_velocity(1.0, 0.0, (3.0, -4.0, 12.0)), (0.0, 0.0, 0.0)
        )
        # Only outside the horizon
        with self.assertRaisesRegex(ValueError, "outside the horizon"):
            zamo_velocity(1.0, 0.5, (1.5, 0.0, 0.0))

    def test_equatorial_orbit_velocity(self):
        mass = 1.3
        for spin in [0.0, 0.7, -0.5, 0.99]:
            for prograde in [True, False]:
                for distance in [8.0, 50.0]:
                    with self.subTest(
                        spin=spin, prograde=prograde, distance=distance
                    ):
                        # Any point in the equatorial plane
                        angle = 0.3
                        position = (
                            distance * mass * np.cos(angle),
                            distance * mass * np.sin(angle),
                            0.0,
                        )
                        velocity = np.array(
                            equatorial_orbit_velocity(
                                mass, spin, position, prograde=prograde
                            )
                        )
                        # Rigid rotation about z: Omega = v / (z x position)
                        self.assertEqual(velocity[2], 0.0)
                        omega = velocity[1] / position[0]
                        npt.assert_allclose(
                            velocity,
                            omega * np.array([-position[1], position[0], 0.0]),
                        )
                        # Prograde orbits rotate with the black hole
                        sense = np.sign(omega) * (1.0 if spin >= 0.0 else -1.0)
                        self.assertEqual(sense > 0.0, prograde)

                        # The orbit is a geodesic. For the Killing vector
                        # k = d_t + Omega d_phi of a stationary axisymmetric
                        # spacetime, a circular orbit at radius R is a
                        # geodesic iff d/dR (g_ab k^a k^b) = 0 at fixed
                        # Omega. Evaluate along the x axis, where
                        # d_phi = (0, R, 0).
                        def norm(cylindrical_radius):
                            k = np.array(
                                [1.0, 0.0, omega * cylindrical_radius, 0.0]
                            )
                            return (
                                k
                                @ kerr_schild_spacetime_metric(
                                    mass, spin, (cylindrical_radius, 0.0, 0.0)
                                )
                                @ k
                            )

                        radius = distance * mass
                        step = 1e-4 * radius
                        self.assertLess(norm(radius), 0.0)
                        derivative = (
                            norm(radius + step) - norm(radius - step)
                        ) / (2.0 * step)
                        self.assertLess(abs(derivative), 1e-8)
        # Schwarzschild: Kepler's law, Omega^2 = M / r^3
        velocity = equatorial_orbit_velocity(1.0, 0.0, (0.0, 50.0, 0.0))
        npt.assert_allclose(
            velocity, (-np.sqrt(1.0 / 50.0**3) * 50.0, 0.0, 0.0)
        )
        # Invalid positions
        with self.assertRaisesRegex(ValueError, "equatorial plane"):
            equatorial_orbit_velocity(1.0, 0.5, (10.0, 0.0, 1.0))
        with self.assertRaisesRegex(ValueError, "ring singularity"):
            equatorial_orbit_velocity(1.0, 0.5, (0.4, 0.0, 0.0))
        # The circular photon orbit of Schwarzschild is at r = 3M
        with self.assertRaisesRegex(ValueError, "photon"):
            equatorial_orbit_velocity(1.0, 0.0, (2.9, 0.0, 0.0))
        equatorial_orbit_velocity(1.0, 0.0, (3.1, 0.0, 0.0))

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
        # The ray tracer and `flat_space_view_directions` must agree, also on
        # the aberration of a moving camera
        for projection, velocity in [
            ("perspective", (0.0, 0.0, 0.0)),
            ("spherical", (0.0, 0.0, 0.0)),
            ("perspective", (-0.3, 0.2, 0.4)),
            ("spherical", (-0.3, 0.2, 0.4)),
        ]:
            camera = CameraSetup(
                distance=50.0,
                inclination=60.0,
                resolution=(6, 4),
                projection=projection,
                velocity=velocity,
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
            args
            + ["--force", "--projection", "spherical"]
            + ["--velocity", "-0.3", "0", "0"],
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
        result = runner.invoke(
            render_black_hole_command, args + ["--velocity", "0.8", "0.6", "0"]
        )
        self.assertNotEqual(result.exit_code, 0)
        # An observer on a circular equatorial orbit
        result = runner.invoke(
            render_black_hole_command,
            args + ["--force", "--observer", "retrograde-equatorial-orbit"],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        # The ZAMO works at any inclination
        result = runner.invoke(
            render_black_hole_command,
            args + ["--force", "--observer", "zamo", "--inclination", "60"],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        # Either a velocity or an observer
        result = runner.invoke(
            render_black_hole_command,
            args
            + ["--force", "--observer", "equatorial-orbit"]
            + ["--velocity", "0", "0.1", "0"],
        )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("not both", result.output)
        # Equatorial orbits need an inclination of 90 degrees
        for inclination in ["60", "89.9", "270"]:
            result = runner.invoke(
                render_black_hole_command,
                args
                + ["--force", "--observer", "equatorial-orbit"]
                + ["--inclination", inclination],
            )
            self.assertNotEqual(result.exit_code, 0)
            self.assertIn("inclination must be 90", result.output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main(verbosity=2)
