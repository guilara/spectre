# Distributed under the MIT License.
# See LICENSE.txt for details.

import glob
import os
import shutil
import unittest

import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.Visualization.RenderBeams as rb
from spectre.Informer import unit_test_build_path
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    FILTER_RADIUS,
    TIME_LIMIT_REACHED,
    display_image,
    flat_space_beams,
    linear_to_srgb,
    merge_beams,
    oriented_source_basis,
    pixel_footprints,
    quadrature_nodes,
    render_beam_files,
    render_beams,
    subdivision_samples,
    synthetic_beams,
)
from spectre.Visualization.RenderBlackHole import render_black_hole_command

try:
    import spectre.RayTracer as ray_tracer
    from spectre.RayTracer.ReadBeams import fingerprint
    from spectre.RayTracer.ReadBeams import (
        oriented_source_basis as reader_source_basis,
    )
except ImportError:
    # The ray tracer is only built with Kokkos
    ray_tracer = None

requires_ray_tracer = unittest.skipIf(
    ray_tracer is None, "The ray tracer is only built with Kokkos."
)


def normalized(vector):
    vector = np.asarray(vector, dtype=float)
    return vector / np.linalg.norm(vector)


def single_pixel_beams(n, sky_map, pixel_jacobian, **kwargs):
    """A 1 x 1 image whose footprint has the sky map T = J A."""
    n = normalized(n)
    e1, e2 = oriented_source_basis(n)
    angular_jacobian = np.asarray(sky_map) @ np.linalg.inv(pixel_jacobian)
    # S_A = e_a J_aA
    sky_jacobian = np.outer(e1, angular_jacobian[0]) + np.outer(
        e2, angular_jacobian[1]
    )
    return synthetic_beams(
        (1, 1),
        n[np.newaxis],
        sky_jacobian[np.newaxis],
        np.asarray(pixel_jacobian, dtype=float)[np.newaxis],
        **kwargs,
    )


def solid_angles(arrays, resolution):
    """|det A| of one central sample per pixel, as an image."""
    nx, ny = resolution
    order = np.argsort(arrays["RayIndex"])
    return np.abs(np.linalg.det(arrays["PixelJacobian"][order])).reshape(ny, nx)


def constant_sky(color):
    color = np.asarray(color, dtype=float)
    return lambda x: np.tile(color, (len(x), 1))


class TestRenderBeams(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if ray_tracer is not None:
            # Kokkos runs on a fixed number of threads per process, so all
            # tests (including the CLI) use the same number
            ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/RenderBeams"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def test_quadrature_nodes(self):
        nodes, weights = quadrature_nodes(3, 4, radius=2.0)
        r = 2.0 * np.sqrt((np.arange(3) + 0.5) / 3)
        phi = 2.0 * np.pi * (np.arange(4) + 0.5) / 4
        # Radial index outer
        npt.assert_allclose(
            nodes[5],
            r[1] * np.array([np.cos(phi[1]), 0.0])
            + r[1] * np.array([0.0, np.sin(phi[1])]),
        )
        npt.assert_allclose(np.linalg.norm(nodes, axis=-1), np.repeat(r, 4))
        npt.assert_allclose(weights, np.exp(-np.repeat(r, 4) ** 2))
        # Point symmetric for an even azimuthal count
        nodes, _ = quadrature_nodes()
        npt.assert_allclose(
            np.sort(nodes, axis=0), np.sort(-nodes, axis=0), atol=1e-15
        )
        for counts in [(0, 4), (3, 0), (1.5, 4)]:
            with self.assertRaises(ValueError):
                quadrature_nodes(*counts)

    def test_source_basis(self):
        rng = np.random.default_rng(3)
        directions = np.concatenate(
            [
                rng.normal(size=(20, 3)),
                # Ties go to the lowest index
                [[1.0, 1.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                [[0.0, 1.0, 1.0], [-1.0, 1.0, -1.0]],
            ]
        )
        n = directions / np.linalg.norm(directions, axis=-1, keepdims=True)
        e1, e2 = oriented_source_basis(n)
        npt.assert_allclose(np.linalg.norm(e1, axis=-1), 1.0, rtol=1e-14)
        npt.assert_allclose(np.einsum("ri,ri->r", e1, n), 0.0, atol=1e-15)
        npt.assert_allclose(np.cross(e1, e2), n, atol=1e-15)
        # Projects the Cartesian axis least aligned with n
        npt.assert_allclose(e1[-5], normalized([2.0, -1.0, -1.0]))
        npt.assert_allclose(e1[-3], [0.0, 1.0, 0.0], atol=1e-15)
        npt.assert_allclose(e1[-2], [1.0, 0.0, 0.0])
        if ray_tracer is not None:
            reader_e1, reader_e2 = reader_source_basis(n)
            npt.assert_allclose(e1, reader_e1, rtol=1e-15, atol=1e-15)
            npt.assert_allclose(e2, reader_e2, rtol=1e-15, atol=1e-15)

    def test_ownership_and_encoding(self):
        rows = {"PixelOffset": np.array([[-0.25, 0.0], [0.25, 0.0]])}
        npt.assert_equal(
            rb._node_owners(
                rows,
                np.array([0]),
                np.array([2]),
                np.array([[0.0, 0.0], [0.125, 0.0]]),
            ),
            [[0, 1]],
        )
        npt.assert_equal(
            rb.subdivision_grid(2),
            [[-0.25, -0.25], [0.25, -0.25], [-0.25, 0.25], [0.25, 0.25]],
        )
        npt.assert_allclose(
            rb.sky_point([0, 0, 1], [[1, 0, 0], [0, 1, 0]], [0, np.pi / 2]),
            [0, 1, 0],
            atol=1.0e-15,
        )
        self.assertTrue(rb._same_value(np.nan, np.nan))
        self.assertFalse(rb._same_value("1", 1))
        npt.assert_allclose(
            rb.srgb_to_linear([-1, 0.02, 0.5, 2]),
            [0, 0.02 / 12.92, 0.21404114048223255, 1],
        )
        arrays, meta = flat_space_beams((3, 2), extent=(40.0, 20.0))
        image = render_beams(arrays, meta, constant_sky([0.25, 0.5, 1.0]))
        nodes = rb.beam_node_diagnostics(image, [5, 1])
        npt.assert_equal(nodes.owner_row[:, 0], [5, 1])
        npt.assert_equal(nodes.sample_id, 0)
        npt.assert_equal(nodes.ray_status, 1)
        npt.assert_allclose(
            nodes.solid_angle, image.pixel_solid_angle.ravel()[[5, 1]]
        )

    def test_constant_sky(self):
        resolution = (6, 4)
        arrays, metadata = flat_space_beams(
            resolution, extent=(50.0, 35.0), forward=(0.3, -1.0, 0.2)
        )
        color = np.array([0.25, 0.5, 1.0])
        image = render_beams(arrays, metadata, constant_sky(color))
        solid_angle = solid_angles(arrays, resolution)
        npt.assert_allclose(image.pixel_solid_angle, solid_angle, rtol=1e-14)
        npt.assert_allclose(
            image.linear, solid_angle[..., np.newaxis] * color, rtol=1e-13
        )
        self.assertTrue(np.all(image.masks["escaped"]))
        for name in ["captured", "mixed", "masked", "degenerate"]:
            self.assertFalse(np.any(image.masks[name]), name)
        self.assertEqual(len(image.subdivision_requests), 0)
        # Pixel g = i_x + N_x i_y is at row i_y and column i_x
        for ray, pixel_jacobian in zip(
            arrays["RayIndex"], arrays["PixelJacobian"]
        ):
            row, column = divmod(int(ray), resolution[0])
            self.assertAlmostEqual(
                image.pixel_solid_angle[row, column],
                abs(np.linalg.det(pixel_jacobian)),
                delta=1e-14 * abs(np.linalg.det(pixel_jacobian)),
            )
        # The rows may come in any order
        permutation = np.random.default_rng(1).permutation(
            len(arrays["RayIndex"])
        )
        shuffled = {
            name: values[permutation] for name, values in arrays.items()
        }
        npt.assert_array_equal(
            render_beams(shuffled, metadata, constant_sky(color)).linear,
            image.linear,
        )
        # The linear image stays unmodified and the display is a copy
        linear = image.linear.copy()
        self.assertFalse(image.linear.flags.writeable)
        display = display_image(image)
        self.assertFalse(np.shares_memory(display, image.linear))
        npt.assert_array_equal(image.linear, linear)
        npt.assert_allclose(
            display,
            np.broadcast_to(linear_to_srgb(color), display.shape),
            rtol=1e-13,
        )
        display = display_image(image, exposure=4.0, tone_mapping="reinhard")
        npt.assert_allclose(
            display[0, 0], linear_to_srgb(4.0 * color / (1.0 + 4.0 * color))
        )
        npt.assert_array_equal(image.linear, linear)
        # The solid angles add up to that of the field of view
        arrays, _ = flat_space_beams((24, 16), extent=(50.0, 35.0))
        half_angles = np.radians([50.0, 35.0]) / 2.0
        npt.assert_allclose(
            np.sum(solid_angles(arrays, (24, 16))),
            4.0 * np.arcsin(np.prod(np.sin(half_angles))),
            rtol=1e-3,
        )

    def test_half_painted_disk(self):
        n = normalized([1.0, 2.0, 3.0])
        e1, e2 = oriented_source_basis(n)
        pixel_jacobian = np.array([[0.02, 0.004], [-0.003, 0.017]])
        shear = np.array([[1.0, 1.5], [0.0, 1.0]])
        nodes, _ = quadrature_nodes()
        for sky_map in [
            0.01 * np.eye(2),
            0.01 * shear,
            0.01 * shear @ np.diag([1.0, -1.0]),
            0.01 * np.diag([0.2, 3.0]),
        ]:
            arrays, metadata = single_pixel_beams(n, sky_map, pixel_jacobian)
            for angle in [0.3, 1.1, 2.0]:
                CAPTURE = dict(sky_map=sky_map, angle=angle)
                tangent = np.array([np.cos(angle), np.sin(angle)])
                # No node lies on the painted edge
                self.assertTrue(
                    np.all(np.abs(nodes @ sky_map.T @ tangent) > 1e-10),
                    CAPTURE,
                )
                edge_normal = tangent[0] * e1 + tangent[1] * e2
                image = render_beams(
                    arrays,
                    metadata,
                    lambda x: ((x - n) @ edge_normal > 0.0).astype(float),
                )
                self.assertEqual(image.linear.shape, (1, 1, 1))
                npt.assert_allclose(
                    image.linear[0, 0, 0],
                    0.5 * abs(np.linalg.det(pixel_jacobian)),
                    rtol=1e-13,
                    err_msg=str(CAPTURE),
                )

    def test_sheared_and_reflected_maps(self):
        n = normalized([1.0, 2.0, 3.0])
        pixel_jacobian = np.array([[0.02, 0.004], [-0.003, 0.017]])
        shear, scale = 1.5, 0.01
        sky_map = scale * np.array([[1.0, shear], [0.0, 1.0]])
        arrays, metadata = single_pixel_beams(n, sky_map, pixel_jacobian)
        footprint = pixel_footprints(
            arrays["SkyDirection"],
            arrays["SkyJacobian"],
            arrays["PixelJacobian"],
        )
        npt.assert_allclose(
            footprint["SkyMap"][0], sky_map, rtol=1e-13, atol=1e-16
        )
        root = np.sqrt(shear**2 + 4.0)
        singular_values = scale * np.array([root + shear, root - shear]) / 2.0
        npt.assert_allclose(
            footprint["SingularValues"][0], singular_values, rtol=1e-13
        )
        npt.assert_allclose(
            footprint["Semiaxes"][0],
            FILTER_RADIUS * singular_values,
            rtol=1e-13,
        )
        # The semiaxes are tangent unit vectors along the columns of U, the
        # eigenvectors of T T^T
        sky_axes = footprint["SkyAxes"][0]
        npt.assert_allclose(
            sky_map @ sky_map.T @ sky_axes,
            sky_axes * singular_values**2,
            atol=1e-18,
        )
        directions = footprint["SemiaxisDirections"][0]
        npt.assert_allclose(directions @ directions.T, np.eye(2), atol=1e-14)
        npt.assert_allclose(directions @ n, 0.0, atol=1e-14)
        npt.assert_allclose(
            sky_map @ footprint["PixelAxes"][0],
            sky_axes * singular_values,
            atol=1e-16,
        )
        self.assertEqual(footprint["Parity"][0], 1.0)
        self.assertFalse(footprint["Degenerate"][0])
        self.assertFalse(footprint["Unresolved"][0])
        npt.assert_allclose(
            footprint["InverseSkyMap"][0] @ sky_map, np.eye(2), atol=1e-12
        )

        # Reflecting the pixel axis 'down' keeps the ellipse and the flux for
        # any sky, and flips the parity
        g1 = normalized([0.3, -0.8, 0.5])
        g2 = normalized([-0.6, 0.1, 0.4])

        def sky(x):
            return np.exp(3.0 * x @ g1) * (1.0 + 0.5 * x @ g2)

        reflection = np.diag([1.0, -1.0])
        reflected_arrays, _ = single_pixel_beams(
            n, sky_map @ reflection, pixel_jacobian @ reflection
        )
        reflected = pixel_footprints(
            reflected_arrays["SkyDirection"],
            reflected_arrays["SkyJacobian"],
            reflected_arrays["PixelJacobian"],
        )
        npt.assert_allclose(
            reflected["SingularValues"], footprint["SingularValues"], rtol=1e-13
        )
        self.assertEqual(reflected["Parity"][0], -1.0)
        npt.assert_allclose(
            render_beams(reflected_arrays, metadata, sky).linear,
            render_beams(arrays, metadata, sky).linear,
            rtol=1e-13,
        )
        # Reflect the source tangent plane after applying the shear.
        mirrored_arrays, _ = single_pixel_beams(
            n, reflection @ sky_map, pixel_jacobian
        )
        mirrored = pixel_footprints(
            mirrored_arrays["SkyDirection"],
            mirrored_arrays["SkyJacobian"],
            mirrored_arrays["PixelJacobian"],
        )
        self.assertEqual(mirrored["Parity"][0], -1.0)
        npt.assert_allclose(
            mirrored["SingularValues"], footprint["SingularValues"], rtol=1e-13
        )
        # A constant sky gives |det A| independently of the shear
        for beams in [arrays, reflected_arrays, mirrored_arrays]:
            npt.assert_allclose(
                render_beams(beams, metadata, constant_sky([2.0])).linear,
                2.0 * abs(np.linalg.det(pixel_jacobian)),
                rtol=1e-13,
            )

        # A rank-one map is degenerate before inversion but still renders
        degenerate_arrays, _ = single_pixel_beams(
            n, scale * np.array([[1.0, 2.0], [0.5, 1.0]]), pixel_jacobian
        )
        degenerate = pixel_footprints(
            degenerate_arrays["SkyDirection"],
            degenerate_arrays["SkyJacobian"],
            degenerate_arrays["PixelJacobian"],
        )
        self.assertTrue(degenerate["Degenerate"][0])
        self.assertTrue(np.all(np.isnan(degenerate["InverseSkyMap"])))
        image = render_beams(degenerate_arrays, metadata, sky)
        self.assertTrue(image.masks["degenerate"][0, 0])
        self.assertTrue(np.all(np.isfinite(image.linear)))
        # A narrow axis below the sky resolution is unresolved
        narrow = FILTER_RADIUS * singular_values[1]
        for sky_resolution, unresolved in [
            (1.01 * narrow, True),
            (0.99 * narrow, False),
        ]:
            flags = pixel_footprints(
                arrays["SkyDirection"],
                arrays["SkyJacobian"],
                arrays["PixelJacobian"],
                sky_resolution=sky_resolution,
            )
            self.assertEqual(flags["Unresolved"][0], unresolved)
            self.assertEqual(
                np.all(np.isnan(flags["InverseSkyMap"])), unresolved
            )
            image = render_beams(
                arrays, metadata, sky, sky_resolution=sky_resolution
            )
            self.assertEqual(image.masks["unresolved"][0, 0], unresolved)

    def test_panorama_seam(self):
        for angle in (359.0, 359.999, np.nextafter(360.0, 0.0), 360.0):
            meta = dict(
                Projection="Spherical(AngularExtent)",
                ProjectionParameter0=angle,
            )
            self.assertEqual(rb.wraps_horizontally(meta), angle == 360.0)
            self.assertFalse(
                rb.wraps_horizontally(
                    dict(meta, Projection="Perspective(OpeningAngle)")
                )
            )
        for angle in (np.nextafter(360.0, 361.0), np.nan, 0):
            with self.assertRaises(ValueError):
                rb.wraps_horizontally(dict(meta, ProjectionParameter0=angle))
        status = np.full(128, ESCAPED)
        status[0] = CAPTURED
        samples, info = flat_space_beams(
            (16, 8), "spherical", (360.0, 90.0), ray_status=status
        )
        parents = rb.subdivision_requests(samples, info)
        self.assertIn(15, parents)
        self.assertNotIn(112, parents)
        samples["SampleId"][0] = 2**53 - 1
        with self.assertRaisesRegex(ValueError, "SampleId"):
            subdivision_samples(samples, [0])
        with self.assertRaisesRegex(ValueError, "verified"):
            merge_beams((samples, dict(info, CacheReusable=0)))
        resolution = (16, 4)
        nx, ny = resolution

        # Symmetric under the reflection across the plane of the forward and
        # up directions, which maps column i to column N_x - 1 - i
        def sky(x):
            return (
                1.0
                + 0.5 * x[:, 0]
                + 0.3 * x[:, 2]
                + 0.2 * x[:, 1] ** 2
                + 0.1 * x[:, 0] * x[:, 2]
            )

        arrays, metadata = flat_space_beams(
            resolution, projection="spherical", extent=(360.0, 90.0)
        )
        image = render_beams(arrays, metadata, sky)
        self.assertTrue(np.all(image.masks["escaped"]))
        # Columns 0 and N_x - 1 meet at the seam behind the camera
        npt.assert_allclose(
            image.linear, image.linear[:, ::-1], rtol=1e-12, atol=1e-16
        )
        npt.assert_allclose(
            image.pixel_solid_angle,
            image.pixel_solid_angle[:, ::-1],
            rtol=1e-12,
        )
        # Shadow edges wrap around the seam
        captured_row, captured_column = 1, 0
        status = np.full(nx * ny, ESCAPED)
        status[captured_row * nx + captured_column] = CAPTURED
        arrays, metadata = flat_space_beams(
            resolution,
            projection="spherical",
            extent=(360.0, 90.0),
            ray_status=status,
        )
        image = render_beams(arrays, metadata, sky)
        rows, columns = np.mgrid[0:ny, 0:nx]
        column_distance = np.minimum(columns, nx - columns)
        expected = (rows - captured_row) ** 2 + column_distance**2 <= 4
        npt.assert_array_equal(image.masks["needs_subdivision"], expected)
        self.assertTrue(expected[1, nx - 1] and expected[1, nx - 2])
        self.assertTrue(np.all(np.isnan(image.linear[expected])))
        # Without the full panorama the edges don't meet
        arrays, metadata = flat_space_beams(
            resolution,
            projection="spherical",
            extent=(337.5, 90.0),
            ray_status=status,
        )
        image = render_beams(arrays, metadata, sky)
        npt.assert_array_equal(
            image.masks["needs_subdivision"],
            (rows - captured_row) ** 2 + columns**2 <= 4,
        )

    def test_shadow_edge_subdivision(self):
        resolution = (8, 3)
        nx, ny = resolution
        extent = (40.0, 15.0)
        edge = 3.4

        def status(ray_index, pixel_offset):
            x = np.asarray(ray_index) % nx + 0.5 + pixel_offset[:, 0]
            return np.where(x < edge, CAPTURED, ESCAPED)

        ray_index = np.arange(nx * ny)
        arrays, metadata = flat_space_beams(
            resolution,
            extent=extent,
            ray_status=status(ray_index, np.zeros((nx * ny, 2))),
        )
        solid_angle = solid_angles(arrays, resolution)

        def sky(x):
            return np.ones(len(x))

        image = render_beams(arrays, metadata, sky)
        # Disks that contain captured and escaped samples
        edge_columns = [1, 2, 3, 4]
        npt.assert_array_equal(
            image.subdivision_requests,
            sorted(row * nx + c for row in range(ny) for c in edge_columns),
        )
        self.assertTrue(np.all(np.isnan(image.linear[:, 1:5])))
        self.assertTrue(np.all(image.masks["needs_subdivision"][:, 1:5]))
        npt.assert_array_equal(image.linear[:, 0], 0.0)
        self.assertTrue(np.all(image.masks["captured"][:, 0]))
        npt.assert_allclose(
            image.linear[:, 5:, 0], solid_angle[:, 5:], rtol=1e-13
        )

        ray_indices, pixel_offsets, sample_ids = subdivision_samples(
            arrays, image.subdivision_requests
        )
        # A 3 x 3 grid without the existing central sample
        self.assertEqual(len(ray_indices), 8 * len(image.subdivision_requests))
        npt.assert_array_equal(
            sample_ids,
            np.tile(np.arange(1, 9), len(image.subdivision_requests)),
        )
        self.assertFalse(np.any(np.all(pixel_offsets == 0.0, axis=1)))
        npt.assert_allclose(
            np.unique(pixel_offsets), [-1.0 / 3.0, 0.0, 1.0 / 3.0]
        )
        refined = flat_space_beams(
            resolution,
            extent=extent,
            ray_index=ray_indices,
            pixel_offset=pixel_offsets,
            sample_id=sample_ids,
            ray_status=status(ray_indices, pixel_offsets),
        )
        merged = merge_beams((arrays, metadata), refined)
        image = render_beams(*merged, sky)
        self.assertEqual(len(image.subdivision_requests), 0)
        self.assertFalse(np.any(image.masks["masked"]))
        # Columns 1 and 2 are fully captured
        npt.assert_array_equal(image.linear[:, 1:3], 0.0)
        self.assertTrue(np.all(image.masks["captured"][:, :3]))
        # The edge crosses the left column of samples in column 3, whose
        # nodes have p_right < -1/6
        nodes, weights = quadrature_nodes()
        self.assertTrue(np.all(np.abs(nodes[:, 0] + 1.0 / 6.0) > 1e-10))
        escaped_fraction = np.sum(weights[nodes[:, 0] > -1.0 / 6.0]) / np.sum(
            weights
        )
        npt.assert_allclose(
            image.linear[:, 3, 0],
            escaped_fraction * solid_angle[:, 3],
            rtol=1e-13,
        )
        self.assertTrue(np.all(image.masks["mixed"][:, 3]))
        npt.assert_allclose(
            image.linear[:, 4:, 0], solid_angle[:, 4:], rtol=1e-13
        )
        self.assertTrue(np.all(image.masks["escaped"][:, 4:]))
        # Merging needs the same configuration and distinct keys
        with self.assertRaisesRegex(ValueError, "different configurations"):
            merge_beams(
                (arrays, metadata),
                flat_space_beams(resolution, extent=(40, 16)),
            )
        with self.assertRaisesRegex(ValueError, "repeat"):
            merge_beams((arrays, metadata), (arrays, metadata))

    def test_failed_ray(self):
        resolution = (5, 5)
        nx, ny = resolution
        status = np.full(nx * ny, ESCAPED)
        status[12] = FAILED
        status[7] = TIME_LIMIT_REACHED
        beam_valid = status == ESCAPED
        beam_valid[17] = False
        arrays, metadata = flat_space_beams(
            resolution, ray_status=status, beam_valid=beam_valid
        )
        image = render_beams(arrays, metadata, constant_sky([2.0, 2.0, 2.0]))
        expected = {
            "failed": (2, 2),
            "time_limit_reached": (1, 2),
            "unavailable": (3, 2),
        }
        for name, pixel in expected.items():
            mask = np.zeros((ny, nx), dtype=bool)
            mask[pixel] = True
            npt.assert_array_equal(image.masks[name], mask, err_msg=name)
            self.assertTrue(np.all(np.isnan(image.linear[pixel])))
        masked = image.masks["masked"]
        self.assertEqual(np.sum(masked), 3)
        # Failed rays don't make shadow edges
        self.assertEqual(len(image.subdivision_requests), 0)
        npt.assert_allclose(
            image.linear[~masked],
            2.0
            * solid_angles(arrays, resolution)[~masked][:, np.newaxis]
            * np.ones(3),
            rtol=1e-13,
        )
        display = display_image(image)
        npt.assert_array_equal(display[masked], 0.5)
        npt.assert_allclose(display[~masked], 1.0)

        # A fully captured region contributes zero flux, without the sky
        def sky(x):
            if len(x) > 0:
                raise AssertionError("Evaluated the sky for captured rays.")
            return np.zeros((0, 3))

        arrays, metadata = flat_space_beams(
            resolution, ray_status=np.full(nx * ny, CAPTURED)
        )
        image = render_beams(arrays, metadata, sky)
        npt.assert_array_equal(image.linear, 0.0)
        self.assertTrue(np.all(image.masks["captured"]))
        self.assertEqual(len(image.subdivision_requests), 0)
        npt.assert_array_equal(display_image(image), 0.0)

    def test_unselected_failed_sample(self):
        arrays, metadata = flat_space_beams(
            (1, 1),
            ray_index=[0, 0],
            pixel_offset=[[-0.25, 0], [0.25, 0]],
            ray_status=[ESCAPED, FAILED],
        )
        # The only node lies to the left, nearest the escaped sample.
        image = render_beams(
            arrays, metadata, constant_sky([1.0]), num_radial=1, num_azimuthal=1
        )
        self.assertTrue(image.masks["failed"][0, 0])
        self.assertTrue(np.isnan(image.linear[0, 0, 0]))

    def test_quadrature_convergence(self):
        n = normalized([0.3, -0.5, 0.8])
        e1, e2 = oriented_source_basis(n)
        sky_map = np.array([[0.12, 0.05], [-0.03, 0.09]])
        pixel_jacobian = np.array([[0.011, 0.002], [0.0, 0.009]])
        arrays, metadata = single_pixel_beams(n, sky_map, pixel_jacobian)
        direction = normalized(n + 2.0 * e1 - e2)

        def sky(x):
            return np.exp(2.0 * x @ direction)

        # Reference: Gauss-Legendre in u = |p|^2 / R^2, where the azimuthal
        # average is smooth, and many azimuthal midpoints
        u, u_weights = np.polynomial.legendre.leggauss(48)
        u, u_weights = (u + 1.0) / 2.0, u_weights / 2.0
        phi = 2.0 * np.pi * (np.arange(256) + 0.5) / 256
        p = (FILTER_RADIUS * np.sqrt(u))[:, np.newaxis, np.newaxis] * np.stack(
            [np.cos(phi), np.sin(phi)], axis=-1
        )
        d = p @ sky_map.T
        norm = np.linalg.norm(d, axis=-1, keepdims=True)
        x = (
            n * np.cos(norm)
            + (d[..., :1] * e1 + d[..., 1:] * e2) * np.sin(norm) / norm
        )
        weights = u_weights[:, np.newaxis] * np.exp(-4.0 * u)[:, np.newaxis]
        intensity = np.exp(2.0 * x @ direction)
        reference = np.average(intensity.mean(axis=1), weights=weights[:, 0])
        solid_angle = abs(np.linalg.det(pixel_jacobian))
        errors = []
        for num_radial in [4, 8, 16, 32]:
            image = render_beams(
                arrays, metadata, sky, num_radial=num_radial, num_azimuthal=64
            )
            errors.append(abs(image.linear[0, 0, 0] / solid_angle - reference))
        errors = np.array(errors)
        # Second order in N_r
        ratios = errors[:-1] / errors[1:]
        self.assertTrue(np.all((ratios > 3.0) & (ratios < 5.0)), ratios)
        self.assertLess(errors[-1], 1e-4 * reference)

    def test_metadata_checks(self):
        arrays, metadata = flat_space_beams((3, 2))
        sky = constant_sky([1.0])
        render_beams(arrays, metadata, sky)
        for key, value, message in [
            ("SchemaVersion", 2.0, "schema version 2"),
            ("NumRays", 5.0, "NumRays = 5"),
            ("OnlyUpperHalf", 1.0, "upper half"),
            ("ResolutionRight", 2.5, "ResolutionRight"),
        ]:
            with self.assertRaisesRegex(ValueError, message):
                render_beams(arrays, dict(metadata, **{key: value}), sky)
        incomplete = dict(metadata)
        del incomplete["ResolutionDown"]
        with self.assertRaisesRegex(ValueError, "lacks the entries"):
            render_beams(arrays, incomplete, sky)
        with self.assertRaisesRegex(ValueError, "Projection"):
            render_beams(
                arrays,
                metadata,
                sky,
                expected_metadata={"Projection": "Spherical(AngularExtent)"},
            )
        render_beams(
            arrays,
            metadata,
            sky,
            expected_metadata={"Projection": "Perspective(OpeningAngle)"},
        )
        with self.assertRaisesRegex(ValueError, "unit SkyDirection"):
            render_beams(
                dict(arrays, SkyDirection=2 * arrays["SkyDirection"]),
                metadata,
                sky,
            )
        missing = dict(arrays)
        del missing["SkyJacobian"]
        with self.assertRaisesRegex(ValueError, "SkyJacobian"):
            render_beams(missing, metadata, sky)
        reshaped = dict(arrays, PixelJacobian=arrays["PixelJacobian"][:, 0])
        with self.assertRaisesRegex(ValueError, "shape"):
            render_beams(reshaped, metadata, sky)
        out_of_range = dict(arrays, RayIndex=arrays["RayIndex"] + 1)
        with self.assertRaisesRegex(ValueError, "exceed"):
            render_beams(out_of_range, metadata, sky)
        repeated = {
            name: np.concatenate([values, values[:1]])
            for name, values in arrays.items()
        }
        with self.assertRaisesRegex(ValueError, "repeat"):
            render_beams(repeated, metadata, sky)
        with self.assertRaisesRegex(ValueError, "shape"):
            render_beams(arrays, metadata, lambda x: np.ones((len(x), 2, 2)))
        with self.assertRaisesRegex(ValueError, "non-finite"):
            render_beams(arrays, metadata, lambda x: np.full(len(x), np.nan))
        with self.assertRaises(ValueError):
            render_beams(arrays, metadata, sky, num_radial=0)

    @requires_ray_tracer
    def test_fingerprint(self):
        arrays, metadata = flat_space_beams((3, 2))
        sky = constant_sky([1.0])
        expected = fingerprint(metadata)
        self.assertIsNotNone(expected)
        render_beams(arrays, metadata, sky, expected_fingerprint=expected)
        with self.assertRaisesRegex(ValueError, "different fingerprint"):
            render_beams(arrays, metadata, sky, expected_fingerprint="0" * 64)
        with self.assertRaisesRegex(ValueError, "unavailable"):
            render_beams(
                arrays,
                dict(metadata, CacheReusable=0.0),
                sky,
                expected_fingerprint=expected,
            )
        # The sky isn't part of the fingerprint
        render_beams(
            arrays,
            dict(metadata, SkyTexture="Stars"),
            sky,
            expected_fingerprint=expected,
        )

    @requires_ray_tracer
    def test_replay_saved_beams(self):
        resolution = (4, 3)
        camera = ray_tracer.Camera(
            position=[20.0, 0.0, 0.0],
            focus=[0.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=ray_tracer.PerspectiveProjection(
                opening_angle=[30.0, 20.0]
            ),
            resolution=list(resolution),
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=200.0,
        )
        file_name = self.path("Beams.h5")
        arrays, metadata = ray_tracer.trace_beams(
            ray_tracer.Minkowski(),
            camera,
            target_radius=40.0,
            background_id="Minkowski",
            output_file_name=file_name,
        )
        color = [0.2, 0.4, 0.6]
        image = render_beam_files(
            [file_name],
            constant_sky(color),
            expected_fingerprint=fingerprint(metadata),
        )
        npt.assert_array_equal(
            image.linear,
            render_beams(arrays, metadata, constant_sky(color)).linear,
        )
        npt.assert_allclose(
            image.linear,
            solid_angles(arrays, resolution)[..., np.newaxis] * color,
            rtol=1e-13,
        )
        with self.assertRaisesRegex(ValueError, "different fingerprint"):
            render_beam_files(
                [file_name], constant_sky(color), expected_fingerprint="0" * 64
            )
        # The solver's footprints match the flat-space fixture of the camera
        fixture, _ = flat_space_beams(
            resolution,
            extent=(30.0, 20.0),
            forward=(-1.0, 0.0, 0.0),
            up=(0.0, 0.0, 1.0),
        )
        order = np.argsort(arrays["RayIndex"])
        solver_maps = pixel_footprints(
            arrays["SkyDirection"][order],
            arrays["SkyJacobian"][order],
            arrays["PixelJacobian"][order],
        )["SkyMap"]
        fixture_maps = pixel_footprints(
            fixture["SkyDirection"],
            fixture["SkyJacobian"],
            fixture["PixelJacobian"],
        )["SkyMap"]
        npt.assert_allclose(
            solver_maps,
            fixture_maps,
            atol=1e-5 * np.max(np.abs(fixture_maps)),
        )

    @requires_ray_tracer
    def test_cli(self):
        runner = CliRunner()
        prefix = self.path("Beams")
        args = [
            "--beams",
            "--resolution",
            "4",
            "3",
            "--fov",
            "60",
            "--distance",
            "30",
            "--escape-radius",
            "60",
            "--num-threads",
            "1",
            "-o",
            prefix,
        ]
        result = runner.invoke(
            render_black_hole_command, args, catch_exceptions=False
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        for suffix in [".png", "_linear.npz", "_sky.png", "_beams.h5"]:
            self.assertTrue(os.path.exists(prefix + suffix), suffix)
        # No single-ray outputs
        for suffix in [".h5", "_flat.png"]:
            self.assertFalse(os.path.exists(prefix + suffix), suffix)
        live = np.load(prefix + "_linear.npz")
        self.assertEqual(live["linear"].shape, (3, 4, 3))
        self.assertTrue(np.any(live["mask_captured"] | live["mask_mixed"]))
        beam_files = sorted(glob.glob(prefix + "_beams*.h5"))

        # Replay the saved beams without tracing
        replay_prefix = self.path("Replay")
        replay_args = ["-o", replay_prefix]
        for beam_file in beam_files:
            replay_args += ["--replay-beams", beam_file]
        result = runner.invoke(
            render_black_hole_command, replay_args, catch_exceptions=False
        )
        self.assertEqual(result.exit_code, 0, msg=result.output)
        replay = np.load(replay_prefix + "_linear.npz")
        for name in live.files:
            npt.assert_array_equal(replay[name], live[name], err_msg=name)
        # The files fix the camera and black hole
        result = runner.invoke(
            render_black_hole_command, replay_args + ["--mass", "2"]
        )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("--mass", result.output)
        result = runner.invoke(
            render_black_hole_command, replay_args + ["--beams"]
        )
        self.assertNotEqual(result.exit_code, 0)
        result = runner.invoke(
            render_black_hole_command,
            replay_args + ["--beam-fingerprint", "0" * 64],
        )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("fingerprint", result.output)

        # Don't overwrite the beams unless forced
        result = runner.invoke(render_black_hole_command, args)
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("--force", result.output)
        # Beams integrate footprints, so they don't supersample, and they
        # render a single frame
        for extra in [["-K", "2"], ["--num-frames", "2"]]:
            result = runner.invoke(
                render_black_hole_command, args + ["--force"] + extra
            )
            self.assertNotEqual(result.exit_code, 0, extra)
        # Beam options need the beams
        result = runner.invoke(
            render_black_hole_command,
            ["--exposure", "2", "-o", self.path("Rays")],
        )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("--beams", result.output)


if __name__ == "__main__":
    unittest.main(verbosity=2)
