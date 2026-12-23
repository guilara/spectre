# Distributed under the MIT License.
# See LICENSE.txt for details.

import dataclasses
import hashlib
import json
import logging
import os
import shutil
import unittest
from unittest import mock

import h5py
import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
import spectre.Visualization.BeamValidation as bridge
from spectre.Informer import unit_test_build_path
from spectre.RayTracer.ReadBeams import ARRAYS, LEGEND, cache_key
from spectre.Visualization.BeamRefinement import (
    BeamSet,
    load_beams,
    partition_ranks,
    trace_and_refine,
)
from spectre.Visualization.BeamValidation import (
    CAPTURED_OUTCOME,
    FLAGGED_CROSSING,
    OUTCOMES,
    SKY,
    Selection,
    analyze_anchors,
    analyze_quadrature,
    analyze_validation,
    angle_between,
    angular_statistics,
    beam_central_outcomes,
    beam_outcomes,
    build_request,
    check_live_configuration,
    chunk_path,
    compare_nodes,
    crossing_flags,
    execute_request,
    extrapolation_statistics,
    minimal_rotation,
    plan_validation,
    read_reference_chunk,
    read_reference_files,
    read_request,
    reference_outcomes,
    relative_l2,
    select_controls,
    smooth_sky,
    summarize_request,
    transported_footprint_difference,
    validate_beams_command,
    weighted_quantile,
    white_sky,
    write_analysis,
    write_reference_chunk,
    write_request,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    SAMPLE_CLASSES,
    TIME_LIMIT_REACHED,
    _node_owners,
    beam_node_diagnostics,
    flat_space_beams,
    quadrature_nodes,
    render_beams,
    sky_point,
    synthetic_beams,
)
from spectre.Visualization.RenderBlackHole import render_black_hole_command

TARGET_RADIUS = 100.0
RESOLUTION = (13, 9)
EXTENT = (40.0, 30.0)
# A captured disk around the center of pixel (6, 4) in continuous pixel
# coordinates (right, down) with radius 0.4, as in Test_BeamRefinement
BLOB = (6.5, 4.5, 0.4)
# Roundoff tolerance of reproductions of the same floating-point operations
# in a possibly different order
ROUNDOFF = 1e-13


def outcome(name):
    return OUTCOMES.index(name)


def complete_rows(arrays, geometry):
    """All columns of the beam table for synthetic flat-space samples."""
    num_rows = len(arrays["RayIndex"])
    central = np.asarray(arrays["RayStatus"]) == ESCAPED
    beam_valid = np.asarray(arrays["BeamValid"], dtype=bool)
    n = arrays["SkyDirection"]
    state = np.full((num_rows, 7), np.nan)
    state[central, :3] = TARGET_RADIUS * n[central]
    state[central, 3:6] = -n[central]
    state[central, 6] = 0.0
    sky_jacobian = arrays["SkyJacobian"]
    determinant = np.full(num_rows, np.nan)
    determinant[beam_valid] = np.einsum(
        "ri,ri->r",
        n[beam_valid],
        np.cross(
            sky_jacobian[beam_valid, :, 0], sky_jacobian[beam_valid, :, 1]
        ),
    )
    return dict(
        arrays,
        CentralValid=central,
        Time=np.where(central, TARGET_RADIUS, np.nan),
        State=state,
        LaunchEnergy=np.ones(num_rows),
        LaunchDirection=geometry["SkyDirection"],
        LaunchAxes=np.swapaxes(geometry["SkyJacobian"], -1, -2),
        AngularDeterminant=determinant,
    )


def write_table(file_name, arrays, metadata, frame=0):
    num_rows = len(arrays["RayIndex"])
    rows = np.zeros((num_rows, len(LEGEND)))
    for name, (first, shape, _) in ARRAYS.items():
        start = LEGEND.index(first)
        size = int(np.prod(shape, dtype=int))
        rows[:, start : start + size] = np.asarray(
            arrays[name], dtype=float
        ).reshape(num_rows, size)
    with h5py.File(file_name, "w-") as h5file:
        dataset = h5file.create_dataset(f"Beams/Frame{frame}.dat", data=rows)
        dataset.attrs["Legend"] = np.array(LEGEND, dtype=h5py.string_dtype())
        for key, value in metadata.items():
            dataset.attrs[key] = (
                value if isinstance(value, str) else float(value)
            )


def flat_metadata(overrides=None, batch=0, rank=0, num_ranks=1, samples=0):
    _, metadata = flat_space_beams(RESOLUTION, extent=EXTENT, ray_index=[0])
    metadata.update(
        TargetRadius=TARGET_RADIUS,
        EscapeRadius=np.nan,
        Epoch=0.0,
        AbsTol=1e-6,
        Batch=float(batch),
        Rank=float(rank),
        NumRanks=float(num_ranks),
        NumSamples=float(samples),
    )
    metadata["BackgroundType"] = (
        "ray_tracing::WrappedGr<gr::Solutions::Minkowski<3ul> >"
    )
    metadata.update(overrides or {})
    metadata["CacheKey"] = cache_key(metadata)
    return metadata


def in_blob(ray_index, offsets, blob=BLOB):
    nx = RESOLUTION[0]
    x = ray_index % nx + 0.5 + offsets[:, 0]
    y = ray_index // nx + 0.5 + offsets[:, 1]
    center_x, center_y, radius = blob
    return (x - center_x) ** 2 + (y - center_y) ** 2 < radius**2


class FakeBeamTracer:
    """Flat-space beams with a captured disk, like `trace_beams`."""

    def __init__(self):
        self.num_trace_calls = 0
        self.num_traced_samples = 0
        self.num_probes = 0

    def metadata(self):
        self.num_probes += 1
        return flat_metadata()

    def trace(
        self,
        batch,
        rank=0,
        num_ranks=1,
        output_file_name=None,
        ray_indices=None,
        pixel_offsets=None,
        sample_ids=None,
    ):
        self.num_trace_calls += 1
        num_rays = RESOLUTION[0] * RESOLUTION[1]
        if ray_indices is None:
            ray = np.arange(num_rays)
            offsets = np.zeros((num_rays, 2))
            ids = np.zeros(num_rays, dtype=np.int64)
        else:
            ray = np.asarray(ray_indices).astype(np.int64)
            offsets = np.asarray(pixel_offsets, dtype=float).reshape(-1, 2)
            ids = np.asarray(sample_ids).astype(np.int64)
        num_samples = len(ray)
        start, count = partition_ranks(num_rays, rank, num_ranks)
        own = (ray >= start) & (ray < start + count)
        ray, offsets, ids = ray[own], offsets[own], ids[own]
        self.num_traced_samples += len(ray)
        captured = in_blob(ray, offsets)
        samples = dict(
            ray_index=ray, pixel_offset=offsets, sample_id=ids, extent=EXTENT
        )
        arrays, _ = flat_space_beams(
            RESOLUTION,
            ray_status=np.where(captured, CAPTURED, ESCAPED),
            beam_valid=~captured,
            **samples,
        )
        geometry, _ = flat_space_beams(RESOLUTION, **samples)
        arrays = complete_rows(arrays, geometry)
        metadata = flat_metadata(
            batch=batch, rank=rank, num_ranks=num_ranks, samples=num_samples
        )
        if output_file_name is not None:
            write_table(output_file_name, arrays, metadata)
        return arrays, metadata


def tilt_directions(n, angle):
    """Rotate unit vectors n (m, 3) by 'angle' (m,) towards the unit
    tangent vector along z x n (exact angle between input and output)."""
    n = np.asarray(n, dtype=float)
    angle = np.broadcast_to(np.asarray(angle, dtype=float), len(n))
    tangent = np.cross([0.0, 0.0, 1.0], n)
    tangent /= np.linalg.norm(tangent, axis=-1, keepdims=True)
    return (
        np.cos(angle)[:, np.newaxis] * n
        + np.sin(angle)[:, np.newaxis] * tangent
    )


class FakeReferenceTracer:
    """Counting stand-in for `ReferenceRayTracer`: exact flat-space
    directions at the continuous launch position and the captured disk.

    'overrides' maps a parent to (RayStatus, Crossed) for all its launches.
    'flags' maps (ray, offsets) to the (Ambiguous, Grazing) flags of the
    crossings, 'tilt' to an angle by which the source direction is rotated
    (in the plane of n and z), and 'time_shift' is added to the crossing
    times.
    """

    def __init__(
        self,
        metadata=None,
        overrides=None,
        direction=None,
        flags=None,
        tilt=None,
        time_shift=0.0,
    ):
        self.live_metadata = metadata or flat_metadata()
        self.overrides = overrides or {}
        self.direction = direction
        self.flags = flags
        self.tilt = tilt
        self.time_shift = time_shift
        self.num_calls = 0
        self.num_rays = 0
        self.num_probes = 0
        self.launches = []

    def metadata(self):
        self.num_probes += 1
        return self.live_metadata

    def trace(self, ray_indices, pixel_offsets):
        self.num_calls += 1
        ray = np.asarray(ray_indices).astype(np.int64)
        offsets = np.asarray(pixel_offsets, dtype=float).reshape(-1, 2)
        self.num_rays += len(ray)
        self.launches.extend(
            zip(ray.tolist(), offsets[:, 0].tolist(), offsets[:, 1].tolist())
        )
        if self.direction is not None:
            n = self.direction(ray, offsets)
            captured = np.zeros(len(ray), dtype=bool)
        else:
            geometry, _ = flat_space_beams(
                RESOLUTION, extent=EXTENT, ray_index=ray, pixel_offset=offsets
            )
            n = geometry["SkyDirection"]
            captured = in_blob(ray, offsets)
        status = np.where(captured, CAPTURED, ESCAPED)
        crossed = ~captured
        for parent, (parent_status, parent_crossed) in self.overrides.items():
            status[ray == parent] = parent_status
            crossed[ray == parent] = parent_crossed
        if self.tilt is not None:
            n = tilt_directions(n, self.tilt(ray, offsets))
        ambiguous = np.zeros(len(ray), dtype=bool)
        grazing = np.zeros(len(ray), dtype=bool)
        if self.flags is not None:
            ambiguous, grazing = self.flags(ray, offsets)
            # Only crossings carry flags, as in `trace_reference_rays`
            ambiguous = np.asarray(ambiguous, dtype=bool) & crossed
            grazing = np.asarray(grazing, dtype=bool) & crossed
        state = np.full((len(ray), 7), np.nan)
        state[crossed, :3] = TARGET_RADIUS * n[crossed]
        state[crossed, 3:6] = -n[crossed]
        state[crossed, 6] = 0.0
        return {
            "RayStatus": status.astype(np.int32),
            "DegeneratePole": np.zeros(len(ray), dtype=bool),
            "Crossed": crossed,
            "Ambiguous": ambiguous,
            "Grazing": grazing,
            "LaunchEnergy": np.ones(len(ray)),
            "Time": np.where(crossed, TARGET_RADIUS + self.time_shift, np.nan),
            "State": state,
            "SkyDirection": np.where(crossed[:, None], n, np.nan),
            "LaunchDirection": n,
        }


def never_called():
    raise AssertionError("The tracer must not be constructed.")


def file_hashes(paths):
    result = {}
    for path in paths:
        with open(path, "rb") as open_file:
            result[path] = hashlib.sha256(open_file.read()).hexdigest()
    return result


def chunk_arrays(path):
    _, arrays = read_reference_chunk(path)
    return arrays


class TestBeamValidation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamValidation"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def frame(self, rounds=1, name="Frame"):
        """Beam files of the fixture with 'rounds' refinement rounds, loaded
        back from disk."""
        _, files = trace_and_refine(
            FakeBeamTracer(),
            rounds,
            beam_file_prefix=self.path(name + "_beams"),
        )
        return load_beams(files), files

    # 1. Production nodes, assignments and rendering
    def test_footprint_images(self):
        from types import SimpleNamespace

        rows = dict(
            RayIndex=np.array([0, 0, 1]),
            SampleId=np.array([0, 1, 0]),
            PixelOffset=np.array([[0.25, 0], [-0.25, 0], [0, 0]]),
            RayStatus=np.array([1, 1, 2]),
            BeamValid=np.array([True, True, False]),
        )
        footprints = dict(
            AngularJacobian=np.tile([[2.0, 1.0], [0.0, -3.0]], (3, 1, 1)),
            SingularValues=np.tile([4.0, 1.0], (3, 1)),
            SkyMap=np.zeros((3, 3, 2)),
            Parity=np.ones(3),
        )
        img = SimpleNamespace(
            pixel_solid_angle=np.array([[1.0, 2.0]]),
            linear=np.array([1.0, 3.0]),
            masks={"masked": np.array([[False, True]])},
            quadrature=(1, 2, 2),
            footprints=footprints,
            rows=rows,
        )
        result = bridge.central_footprints(img)
        npt.assert_equal(result["Row"], [[0, 2]])
        npt.assert_equal(result["RSigmaMax"], [[8, np.nan]])
        npt.assert_allclose(result["DetJ"], [[-6, np.nan]])
        neighbors = bridge.neighbor_footprint_differences(img, [0])
        self.assertEqual(
            [(r["Neighbor"], r["Flag"]) for r in neighbors],
            [([1, 0], "missing")],
        )
        path = self.path("archive.npz")
        np.savez(
            path,
            mask_masked=[[False, False]],
            linear=[2.0, np.nan],
            pixel_solid_angle=[1.0],
        )
        record = bridge.compare_archived_image(img, path)
        self.assertEqual(record["MaskDifferences"], {"masked": 1})
        self.assertEqual(
            record["linear"],
            dict(
                NaNPatternDifferences=1,
                MaxAbsDifference=1.0,
                MaxRelDifference=0.5,
            ),
        )
        self.assertEqual(
            record["pixel_solid_angle"]["ShapeMismatch"], [(1,), (1, 2)]
        )
        npt.assert_equal(
            bridge._edge_parents([0, 12, 24], (5, 5), 2), [True, False, True]
        )
        bins = bridge._histogram_statistics(
            np.array([1.0, 1.5]), np.array([0.25, 0.5]), np.ones(2), [0, 1, 2]
        )
        self.assertEqual([b["RMS"] for b in bins], [0.25, 0.5])
        entry = bridge._flux_by_extent(
            [np.nan, 0], [[0.25, 0.5], [0.75, 0.25]]
        )[0]
        self.assertEqual(entry["MeanMaxRadianceError"], 0.625)
        d = SimpleNamespace(
            weights=np.array([1.0, 3.0]),
            node_class=np.array([[0, 0], [0, 0]]),
            extent=np.array([[4.0, 1.0], [4.0, 4.0]]),
        )
        with mock.patch.object(bridge, "beam_node_diagnostics", return_value=d):
            pop = bridge.population_extrapolation(
                img, threshold=3, weight_fraction=0.25
            )
        self.assertEqual(
            (pop["AnyAboveThreshold"], pop["WeightAboveFraction"]), (1, 0)
        )
        npt.assert_equal(pop["FractionAbove"], [[0.25, 1.0]])
        with mock.patch.dict("sys.modules", {"resource": None}):
            self.assertIsNone(bridge._peak_memory())

    def test_mass_and_records(self):
        from types import SimpleNamespace

        n = np.array([[1.0, 0, 0], [0, 0, 1]])
        npt.assert_equal(bridge.smooth_sky(n), [[1, 0.5, 0.5], [0.5, 0.5, 1]])
        npt.assert_equal(bridge.checker_sky(n), np.ones((2, 3)))
        npt.assert_equal(bridge.beam_outcomes(np.arange(6)), [0, 1, 4, 3, 8, 7])
        values = [2.0, np.nan, 4.0, np.inf]
        self.assertEqual(bridge._mean(values), 3)
        self.assertEqual(bridge._max(values), 4)
        self.assertEqual(
            bridge._jsonable({7: np.array(values)}), {"7": [2, None, 4, None]}
        )
        result = bridge.normalized_pixel([0.25, 0.875], (4, 4))
        self.assertEqual(result["RayIndex"], 13)
        self.assertEqual(result["PointingOffsetPixels"], [0.5, 0])
        d = SimpleNamespace(
            weights=np.array([1.0, 2.0, 5.0]),
            node_class=np.array([[0, 0, 1], [1, 1, 1]]),
            extent=np.array([[3.0, 4.0, 10.0], [2, 5, 6]]),
        )
        stats = bridge.extrapolation_statistics(d, [3])
        npt.assert_equal(stats["MaxExtent"], [4, np.nan])
        npt.assert_equal(stats["ExceedanceFractions"], [[0.25], [0.0]])

    def test_displaced_identity(self):
        launches = [
            [7, -0.25, -0.0],
            [7, 0.0, 0.0],
            [7, -0.25, 0.0],
            [8, -0.25, 0.0],
        ]
        unique = bridge.unique_launches(launches)
        npt.assert_array_equal(unique, [launches[0], launches[1], launches[3]])
        self.assertFalse(np.signbit(unique[:, 2]).any())
        lookup = bridge.ReferenceLookup("scene")
        lookup.rows = {(7, 0.0, 0.0): (0, 0), (7, -0.25, 0.0): (0, 1)}
        table = {
            name: np.zeros((2,) + shape, dtype=dtype)
            for name, (shape, dtype) in bridge.RESULT_ARRAYS.items()
        }
        table["Time"][:] = [-2.0, -9.0]
        lookup.tables.append(table)
        found, values = lookup.get(launches[::-1])
        npt.assert_equal(found, [False, True, True, True])
        npt.assert_equal(values["Time"], [np.nan, -9.0, -2.0, -9.0])
        shifted = unique.copy()
        shifted[0, 1] = np.nextafter(-0.25, 0.0)
        self.assertFalse(lookup.get(shifted)[0][0])

    def test_weighted_endpoints(self):
        x = np.array([[1.0, 0.0, 0.0]] * 3)
        eps = 1.0e-13
        npt.assert_allclose(
            bridge.angle_between(x, [[1, eps, 0], [0, 1, 0], [-1, 0, 0]]),
            [eps, np.pi / 2, np.pi],
            rtol=1.0e-14,
            atol=0,
        )
        stats = bridge.angular_statistics([3.0, 1.0, 2.0], [2, 5, 3])
        self.assertEqual(stats["Median"], 1.0)
        self.assertAlmostEqual(stats["RMS"], np.sqrt(3.5))
        self.assertIsNone(bridge.angular_statistics([1.0], [0.0])["RMS"])
        self.assertIsNone(bridge.relative_l2([1, 2], [0, 0]))
        self.assertAlmostEqual(
            bridge.relative_l2([[3, 0, 0], [0, 4, 0]], [[0, 0, 2], [0, 0, 0]]),
            2.5,
        )

    def test_renderer_bridge(self):
        arrays, metadata = flat_space_beams((3, 2), extent=(40.0, 20.0))
        self.assertAlmostEqual(
            bridge.production_sky_resolution(), 0.025 * np.pi / 8
        )
        npt.assert_equal(
            bridge.texture_sky([[1.0, 0.0, 0.0]]), [[1.0, 1.0, 1.0]]
        )
        image = bridge.render_production(
            BeamSet(arrays, metadata), bridge.white_sky, (3, 5)
        )
        self.assertEqual(image.quadrature, (3, 5, 2.0))
        npt.assert_allclose(
            image.linear[..., 0],
            np.abs(np.linalg.det(arrays["PixelJacobian"])).reshape(2, 3),
        )

    def test_production_nodes(self):
        for num_radial, num_azimuthal in [(8, 16), (3, 5)]:
            nodes, weights = quadrature_nodes(num_radial, num_azimuthal, 2.0)
            for j in range(num_radial):
                for k in range(num_azimuthal):
                    q = j * num_azimuthal + k
                    r = 2.0 * np.sqrt((j + 0.5) / num_radial)
                    phi = 2.0 * np.pi * (k + 0.5) / num_azimuthal
                    npt.assert_allclose(
                        nodes[q], [r * np.cos(phi), r * np.sin(phi)], rtol=1e-15
                    )
                    npt.assert_allclose(
                        weights[q], np.exp(-4.0 * r**2 / 4.0), rtol=1e-15
                    )

    def test_diagnostics_reproduce_rendering(self):
        beam_set, _ = self.frame(rounds=1)
        image = render_beams(
            beam_set.arrays, beam_set.metadata, smooth_sky, 4, 8
        )
        nx, ny = RESOLUTION
        diagnostics = beam_node_diagnostics(image, np.arange(nx * ny))
        again = render_beams(
            beam_set.arrays, beam_set.metadata, smooth_sky, 4, 8
        )
        # Collecting diagnostics doesn't change the image
        npt.assert_array_equal(image.linear, again.linear)
        for name, mask in image.masks.items():
            npt.assert_array_equal(mask, again.masks[name], err_msg=name)
        escaped = diagnostics.node_class == SAMPLE_CLASSES.index("escaped")
        values = np.zeros(escaped.shape + (3,))
        values[escaped] = smooth_sky(diagnostics.direction[escaped])
        flux = (
            np.einsum("q,pqc->pc", diagnostics.weights, values)
            / np.sum(diagnostics.weights)
            * diagnostics.solid_angle[:, None]
        )
        unmasked = ~image.masks["masked"].reshape(-1)
        npt.assert_allclose(
            flux[unmasked],
            image.linear.reshape(nx * ny, 3)[unmasked],
            rtol=ROUNDOFF,
            atol=0.0,
        )
        # Nine-sample parents take the nearest sample (offsets of the 3 x 3
        # grid), and the anchor offset is that sample's
        rows = image.rows
        counts = np.bincount(rows["RayIndex"], minlength=nx * ny)
        refined = np.nonzero(counts == 9)[0]
        self.assertGreater(len(refined), 0)
        for parent in refined:
            own = np.nonzero(rows["RayIndex"] == parent)[0]
            distance = np.sum(
                (diagnostics.nodes[:, None] - rows["PixelOffset"][own][None, :])
                ** 2,
                axis=-1,
            )
            npt.assert_array_equal(
                diagnostics.owner_row[parent], own[np.argmin(distance, axis=1)]
            )
            npt.assert_array_equal(
                diagnostics.owner_offset[parent],
                rows["PixelOffset"][diagnostics.owner_row[parent]],
            )

    def test_tie_goes_to_lowest_sample_id(self):
        rows = {"PixelOffset": np.array([[-0.5, 0.0], [0.5, 0.0]])}
        nodes = np.array([[0.0, 0.3], [0.4, 0.0]])
        owner = _node_owners(rows, np.array([0]), np.array([2]), nodes)
        npt.assert_array_equal(owner, [[0, 1]])

    def test_zero_displacement_and_large_extent(self):
        nodes, _ = quadrature_nodes(4, 8, 2.0)
        scale = 10.0
        n = np.array([[0.0, 0.0, 1.0]])
        # Basis at n: e_1 = x, e_2 = y, so J = scale I and T = scale I
        arrays, metadata = synthetic_beams(
            (1, 1),
            n,
            scale * np.array([[[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]]]),
            np.eye(2)[np.newaxis],
            pixel_offset=nodes[5][np.newaxis],
        )
        image = render_beams(arrays, metadata, white_sky, 4, 8)
        diagnostics = beam_node_diagnostics(image, [0])
        # The node at the sample's offset has zero displacement and n_b = n
        self.assertEqual(diagnostics.extent[0, 5], 0.0)
        npt.assert_array_equal(diagnostics.direction[0, 5], n[0])
        # D_q = |T (p - o)| is not reduced modulo 2 pi
        expected = scale * np.linalg.norm(nodes - nodes[5], axis=-1)
        npt.assert_allclose(diagnostics.extent[0], expected, rtol=1e-14)
        self.assertGreater(np.max(expected), 2.0 * np.pi)
        d = scale * (nodes - nodes[5])
        norm = np.linalg.norm(d, axis=-1)
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.where(norm > 0, np.sin(norm) / norm, 1.0)
        exact = np.stack(
            [ratio * d[:, 0], ratio * d[:, 1], np.cos(norm)], axis=-1
        )
        npt.assert_allclose(diagnostics.direction[0], exact, atol=1e-14)
        stats = extrapolation_statistics(diagnostics)
        npt.assert_allclose(stats["MaxExtent"][0], np.max(expected), rtol=1e-14)
        # Weight above the largest threshold (2 pi) is counted, not wrapped
        self.assertGreater(stats["ExceedanceFractions"][0, -1], 0.0)

    def test_edge_launches_are_not_clipped(self):
        beam_set, _ = self.frame(rounds=0)
        selection = Selection()
        selection.add(0, "pixel")
        request = build_request(beam_set, selection, quadratures=[(4, 8)])
        nodes, weights = quadrature_nodes(4, 8, 2.0)
        table = request.node_table(0)
        npt.assert_array_equal(table[:, 3:5], nodes)
        npt.assert_array_equal(table[:, 5], weights)
        # Launches beyond the image keep their offsets
        launches = request.launches[request.nodes[:, 6].astype(int)]
        npt.assert_array_equal(launches[:, 1:], nodes)
        self.assertLess(np.min(launches[:, 1]), -0.5)
        self.assertTrue(request.selection["Parents"][0]["Edge"])

    # 2. Estimators
    def single_parent(self, beam, ray, beam_dirs, ray_dirs, sky=None):
        weights = np.ones(len(beam))
        return compare_nodes(
            weights,
            np.array([beam]),
            np.array([beam_dirs]),
            np.array([ray]),
            np.array([ray_dirs]),
            np.array([2.0]),
            sky=sky,
        )

    def test_identical_inputs(self):
        rng = np.random.default_rng(1)
        n = rng.normal(size=(1, 6, 3))
        n /= np.linalg.norm(n, axis=-1, keepdims=True)
        beam = np.full((1, 6), SKY)
        beam[0, 2] = CAPTURED_OUTCOME
        n[0, 2] = np.nan
        result = compare_nodes(
            np.linspace(1.0, 2.0, 6), beam, n, beam, n, [0.3], sky=smooth_sky
        )
        self.assertTrue(result["Complete"][0])
        self.assertEqual(result["Disagreement"][0], 0.0)
        self.assertEqual(result["SignedCoverage"][0], 0.0)
        npt.assert_array_equal(result["FluxDifference"], 0.0)
        self.assertEqual(np.nanmax(result["Alpha"]), 0.0)

    def test_known_angles(self):
        for angle in [1e-9, 1e-4, 0.3, 2.0, np.pi - 1e-6]:
            a = np.array([1.0, 0.0, 0.0])
            b = np.array([np.cos(angle), np.sin(angle), 0.0])
            npt.assert_allclose(angle_between(a, b), angle, rtol=1e-9)
            result = self.single_parent([SKY], [SKY], [a], [b])
            npt.assert_allclose(result["Alpha"][0, 0], angle, rtol=1e-9)

    def test_all_captured(self):
        captured = [CAPTURED_OUTCOME] * 4
        nan = [[np.nan] * 3] * 4
        result = self.single_parent(captured, captured, nan, nan, white_sky)
        self.assertTrue(result["Complete"][0])
        npt.assert_array_equal(result["FluxB"], 0.0)
        npt.assert_array_equal(result["FluxR"], 0.0)
        self.assertEqual(result["BothCaptured"][0], 1.0)
        stats = angular_statistics(
            result["Alpha"][0][result["JointValid"][0]], []
        )
        self.assertIsNone(stats["RMS"])
        self.assertIsNone(stats["Max"])
        self.assertIsNone(
            relative_l2(result["FluxDifference"], result["FluxR"])
        )

    def test_opposite_visibility(self):
        z = [0.0, 0.0, 1.0]
        nan = [np.nan] * 3
        result = self.single_parent(
            [SKY, CAPTURED_OUTCOME], [CAPTURED_OUTCOME, SKY], [z, nan], [nan, z]
        )
        self.assertEqual(result["SignedCoverage"][0], 0.0)
        self.assertEqual(result["Disagreement"][0], 1.0)
        self.assertEqual(result["BeamOnlySky"][0], 0.5)
        self.assertEqual(result["RayOnlySky"][0], 0.5)

    def test_decomposition_and_white_sky(self):
        rng = np.random.default_rng(2)
        num_parents, num_nodes = 5, 12
        beam_dirs = rng.normal(size=(num_parents, num_nodes, 3))
        ray_dirs = rng.normal(size=(num_parents, num_nodes, 3))
        beam_dirs /= np.linalg.norm(beam_dirs, axis=-1, keepdims=True)
        ray_dirs /= np.linalg.norm(ray_dirs, axis=-1, keepdims=True)
        beam = np.where(
            rng.random((num_parents, num_nodes)) < 0.7, SKY, CAPTURED_OUTCOME
        )
        ray = np.where(
            rng.random((num_parents, num_nodes)) < 0.7, SKY, CAPTURED_OUTCOME
        )
        beam_dirs[beam != SKY] = np.nan
        ray_dirs[ray != SKY] = np.nan
        weights = rng.random(num_nodes)
        omega = rng.random(num_parents)
        for sky in (smooth_sky, white_sky):
            result = compare_nodes(
                weights, beam, beam_dirs, ray, ray_dirs, omega, sky=sky
            )
            npt.assert_allclose(
                result["CommonSkyTerm"]
                + result["BeamOnlyTerm"]
                + result["RayOnlyTerm"],
                result["FluxDifference"],
                rtol=0.0,
                atol=1e-15,
            )
            npt.assert_allclose(
                result["FluxDifference"],
                result["FluxB"] - result["FluxR"],
                rtol=0.0,
                atol=1e-15,
            )
        # White sky: Ibar_X = f_X in every channel
        npt.assert_allclose(
            result["IbarB"], np.repeat(result["FB"][:, None], 3, 1), rtol=1e-14
        )
        npt.assert_allclose(
            result["IbarR"], np.repeat(result["FR"][:, None], 3, 1), rtol=1e-14
        )

    # 3. Failures and unknown contributions
    def test_unknown_outcomes(self):
        results = {
            "RayStatus": np.array(
                [
                    ESCAPED,
                    CAPTURED,
                    FAILED,
                    TIME_LIMIT_REACHED,
                    ESCAPED,
                    ESCAPED,
                ]
            ),
            "Crossed": np.array([True, False, False, False, False, True]),
            "DegeneratePole": np.zeros(6, dtype=bool),
            "SkyDirection": np.array(
                [[0, 0, 1.0], [np.nan] * 3, [np.nan] * 3, [np.nan] * 3]
                + [[np.nan] * 3, [0.0, 0.0, 2.0]]
            ),
        }
        found = np.array([True, True, True, True, True, False])
        codes = reference_outcomes(results, found)
        self.assertEqual(
            [OUTCOMES[c] for c in codes],
            [
                "sky",
                "captured",
                "failed",
                "time_limit_reached",
                "escaped_without_crossing",
                "missing",
            ],
        )
        results["DegeneratePole"][0] = True
        self.assertEqual(
            OUTCOMES[reference_outcomes(results)[0]], "degenerate_pole"
        )
        results["DegeneratePole"][0] = False
        # A crossing with a non-unit direction is invalid
        self.assertEqual(
            OUTCOMES[reference_outcomes(results)[5]], "invalid_direction"
        )
        # Estimators with unknown contributions: no sky evaluation on
        # captured or unknown nodes, and the missing weight is reported
        evaluated = []

        def recording_sky(directions):
            self.assertTrue(np.all(np.isfinite(directions)))
            evaluated.append(len(directions))
            return np.ones((len(directions), 3))

        z = [0.0, 0.0, 1.0]
        beam = np.array([[SKY] * 6])
        beam_dirs = np.array([[z] * 6])
        ray_dirs = results["SkyDirection"][np.newaxis]
        result = compare_nodes(
            np.ones(6),
            beam,
            beam_dirs,
            codes[np.newaxis],
            ray_dirs,
            [1.0],
            sky=recording_sky,
        )
        self.assertFalse(result["Complete"][0])
        # Unknown: failed, time limit, escaped without crossing, missing
        npt.assert_allclose(result["MissingWeight"][0], 4.0 / 6.0)
        npt.assert_allclose(result["VisibilityUnknownWeight"][0], 3.0 / 6.0)
        self.assertTrue(np.isnan(result["FR"][0]))
        self.assertTrue(np.all(np.isnan(result["FluxB"])))
        # The escaped ray without crossing is visible but has no direction
        npt.assert_allclose(result["BothSky"][0], 2.0 / 6.0)
        self.assertEqual(int(np.sum(result["JointValid"])), 1)
        self.assertEqual(evaluated, [6, 1])
        # Beam nodes of unavailable or missing samples
        npt.assert_array_equal(
            beam_outcomes(np.array([0, 1, 2, 3, 4, 5])),
            [
                outcome(name)
                for name in (
                    "sky",
                    "captured",
                    "failed",
                    "time_limit_reached",
                    "unavailable",
                    "missing",
                )
            ],
        )

    # Flagged reference crossings
    def test_flagged_crossing_outcomes(self):
        nan = [np.nan] * 3
        z = [0.0, 0.0, 1.0]
        results = {
            "RayStatus": np.array([ESCAPED] * 4 + [CAPTURED]),
            "Crossed": np.array([True] * 4 + [False]),
            "DegeneratePole": np.zeros(5, dtype=bool),
            # Node 1 ambiguous, 2 grazing, 3 both; a flag without crossing
            # (node 4) doesn't count
            "Ambiguous": np.array([False, True, False, True, False]),
            "Grazing": np.array([False, False, True, True, True]),
            "SkyDirection": np.array([z] * 4 + [nan]),
        }
        inclusive = reference_outcomes(results)
        conservative = reference_outcomes(results, conservative=True)
        npt.assert_array_equal(inclusive, [SKY] * 4 + [CAPTURED_OUTCOME])
        npt.assert_array_equal(
            conservative, [SKY] + [FLAGGED_CROSSING] * 3 + [CAPTURED_OUTCOME]
        )
        flags = crossing_flags(results, inclusive)
        npt.assert_array_equal(flags["Ambiguous"], [0, 1, 0, 1, 0])
        npt.assert_array_equal(flags["Grazing"], [0, 0, 1, 1, 0])
        npt.assert_array_equal(flags["Both"], [0, 0, 0, 1, 0])
        npt.assert_array_equal(flags["Union"], [0, 1, 1, 1, 0])
        # A missing result stays missing
        self.assertEqual(
            OUTCOMES[
                reference_outcomes(
                    results, found=[1, 0, 1, 1, 1], conservative=True
                )[1]
            ],
            "missing",
        )
        # Estimators with the full normalization W = 15
        weights = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        beam = np.array([[SKY] * 4 + [CAPTURED_OUTCOME]])
        beam_dirs = np.array([[z] * 4 + [nan]])
        ray_dirs = results["SkyDirection"][np.newaxis]

        def compare(ray):
            return compare_nodes(
                weights,
                beam,
                beam_dirs,
                ray[np.newaxis],
                ray_dirs,
                [2.0],
                sky=white_sky,
            )

        kept = compare(inclusive)
        self.assertTrue(kept["Complete"][0])
        self.assertEqual(kept["UncertainVisibilityWeight"][0], 0.0)
        self.assertEqual(int(np.sum(kept["JointValid"])), 4)
        npt.assert_allclose(kept["FluxR"][0], 2.0 * 10.0 / 15.0, rtol=1e-15)
        excluded = compare(conservative)
        # The union of the flags (weights 2 + 3 + 4) counts once
        npt.assert_allclose(
            excluded["UncertainVisibilityWeight"][0], 9.0 / 15.0, rtol=1e-15
        )
        self.assertEqual(excluded["UnknownVisibilityWeight"][0], 0.0)
        npt.assert_allclose(
            excluded["VisibilityUnknownWeight"][0], 9.0 / 15.0, rtol=1e-15
        )
        npt.assert_allclose(
            excluded["MissingWeight"][0], 9.0 / 15.0, rtol=1e-15
        )
        self.assertFalse(excluded["Complete"][0])
        self.assertTrue(np.isnan(excluded["FR"][0]))
        self.assertTrue(np.all(np.isnan(excluded["FluxR"])))
        self.assertTrue(np.all(np.isnan(excluded["FluxB"])))
        # The rest keeps the normalization by W
        npt.assert_allclose(excluded["FB"][0], 10.0 / 15.0, rtol=1e-15)
        npt.assert_allclose(excluded["BothSky"][0], 1.0 / 15.0, rtol=1e-15)
        npt.assert_allclose(excluded["BothCaptured"][0], 5.0 / 15.0, rtol=1e-15)
        self.assertEqual(int(np.sum(excluded["JointValid"])), 1)
        # Flags in the beam table ('BeamReason')
        arrays, _ = flat_space_beams((3, 1), extent=EXTENT)
        arrays = complete_rows(arrays, arrays)
        arrays["BeamReason"] = np.array([0, 3, 4], dtype=np.int32)
        outcome, beam_flags = beam_central_outcomes(arrays, [0, 1, 2])
        npt.assert_array_equal(outcome, [SKY] * 3)
        npt.assert_array_equal(beam_flags["Ambiguous"], [0, 1, 0])
        npt.assert_array_equal(beam_flags["Grazing"], [0, 0, 1])
        npt.assert_array_equal(beam_flags["Union"], [0, 1, 1])

    def test_flagged_crossings_in_analysis(self):
        beam_set, _ = self.frame(rounds=1)
        # Two escaped single-sample parents away from the disk
        flagged, control = 3 + 13 * 4, 9 + 13 * 4
        selection = Selection()
        selection.add(flagged, "flagged")
        selection.add(control, "control")
        request = build_request(beam_set, selection, quadratures=[(4, 8)])

        def flags(ray, offsets):
            own = ray == flagged
            return own & (offsets[:, 0] > 0.5), own & (offsets[:, 1] > 0.5)

        prefix = self.path("Flagged")
        execute_request(
            request, lambda: FakeReferenceTracer(flags=flags), prefix
        )
        lookup = read_reference_files([prefix], request.ray_fingerprint)
        analysis = analyze_quadrature(
            request, 0, beam_set, lookup, {"white": white_sky}
        )
        nodes, weights = quadrature_nodes(4, 8, 2.0)
        total = np.sum(weights)
        ambiguous = nodes[:, 0] > 0.5
        grazing = nodes[:, 1] > 0.5
        union = ambiguous | grazing
        # The fixture has nodes with each flag alone and with both
        self.assertTrue(np.any(ambiguous & ~grazing))
        self.assertTrue(np.any(grazing & ~ambiguous))
        self.assertTrue(np.any(ambiguous & grazing))
        rows = {row["RayIndex"]: row for row in analysis.parent_rows}
        row = rows[flagged]
        counts = row["FlaggedCrossings"]
        for name, mask in (
            ("Ambiguous", ambiguous),
            ("Grazing", grazing),
            ("Both", ambiguous & grazing),
            ("Union", union),
        ):
            self.assertEqual(counts[name]["Nodes"], int(np.sum(mask)), name)
            npt.assert_allclose(
                counts[name]["WeightFraction"],
                np.sum(weights[mask]) / total,
                rtol=1e-14,
            )
        union_weight = counts["Union"]["WeightFraction"]
        npt.assert_allclose(
            union_weight,
            counts["Ambiguous"]["WeightFraction"]
            + counts["Grazing"]["WeightFraction"]
            - counts["Both"]["WeightFraction"],
            rtol=1e-14,
        )
        # Conservative (primary): uncertain visibility, incomplete photometry
        self.assertFalse(row["Masked"])
        self.assertFalse(row["Complete"])
        npt.assert_allclose(
            row["UncertainVisibilityWeight"], union_weight, rtol=1e-14
        )
        self.assertEqual(row["UnknownVisibilityWeight"], 0.0)
        npt.assert_allclose(row["MissingWeight"], union_weight, rtol=1e-14)
        npt.assert_allclose(
            row["RayOutcomeWeights"]["flagged_crossing"],
            union_weight,
            rtol=1e-14,
        )
        npt.assert_allclose(row["FB"], 1.0, rtol=1e-14)
        self.assertTrue(np.isnan(row["FR"]))
        self.assertTrue(np.all(np.isnan(row["Flux"]["white"]["FluxR"])))
        self.assertEqual(row["Angle"]["Count"], int(np.sum(~union)))
        npt.assert_allclose(
            row["Angle"]["Weight"], np.sum(weights[~union]), rtol=1e-14
        )
        # Inclusive: the flagged crossings are sky nodes
        inclusive = row["Inclusive"]
        self.assertTrue(inclusive["Complete"])
        self.assertEqual(inclusive["UncertainVisibilityWeight"], 0.0)
        self.assertEqual(inclusive["MissingWeight"], 0.0)
        npt.assert_allclose(inclusive["FR"], 1.0, rtol=1e-14)
        self.assertEqual(inclusive["Angle"]["Count"], len(nodes))
        self.assertTrue(
            np.all(np.isfinite(inclusive["Flux"]["white"]["FluxR"]))
        )
        # Unflagged parents agree in both variants
        other = rows[control]
        self.assertEqual(other["FlaggedCrossings"]["Union"]["Nodes"], 0)
        self.assertTrue(other["Complete"])
        self.assertEqual(other["Angle"], other["Inclusive"]["Angle"])
        # Groups
        group = analysis.groups["flagged"]
        self.assertEqual(group["CompleteParents"], 0)
        self.assertEqual(group["Inclusive"]["CompleteParents"], 1)
        self.assertEqual(
            group["FlaggedCrossings"]["Union"]["Nodes"], int(np.sum(union))
        )
        npt.assert_allclose(
            group["FlaggedCrossings"]["Union"]["WeightFractionSum"],
            union_weight,
            rtol=1e-14,
        )
        everything = analysis.groups["all"]
        self.assertEqual(everything["CompleteParents"], 1)
        self.assertEqual(everything["Inclusive"]["CompleteParents"], 2)
        self.assertEqual(everything["FlaggedCrossings"]["Both"]["Parents"], 1)
        npt.assert_allclose(
            everything["MeanVisibility"]["UncertainVisibilityWeight"],
            union_weight / 2.0,
            rtol=1e-14,
        )
        self.assertEqual(
            int(np.sum(analysis.node_data["FlaggedCrossing"])),
            int(np.sum(union)),
        )

    # Anchors
    def test_anchor_comparison(self):
        beam_set, _ = self.frame(rounds=1)
        # Disk pixel (9 samples, 5 captured), a refined escaped neighbor (9
        # samples) and a single-sample escaped pixel
        disk, refined, single = 6 + 13 * 4, 7 + 13 * 4, 3 + 13 * 4
        selection = Selection()
        for parent in (disk, refined, single):
            selection.add(parent, "anchors")
        request = build_request(beam_set, selection, quadratures=[(2, 4)])
        self.assertEqual(len(request.anchors), 9 + 9 + 1)
        # Each anchor is one unique launch at its saved offset
        rows = request.anchors[:, 4].astype(int)
        self.assertEqual(len(np.unique(rows)), len(request.anchors))
        npt.assert_array_equal(
            request.launches[rows], request.anchors[:, [0, 2, 3]]
        )
        tilt = 1e-7

        def off_center(offsets):
            return np.any(offsets != 0.0, axis=1)

        def flags(ray, offsets):
            own = ray == refined
            return own & (offsets[:, 0] > 0.0), own & (offsets[:, 1] > 0.0)

        tracer = FakeReferenceTracer(
            overrides={single: (CAPTURED, False)},
            tilt=lambda ray, offsets: np.where(off_center(offsets), tilt, 0.0),
            time_shift=0.25,
            flags=flags,
        )
        prefix = self.path("Anchors")
        execute_request(request, lambda: tracer, prefix)
        lookup = read_reference_files([prefix], request.ray_fingerprint)
        anchors = analyze_anchors(request, beam_set, lookup)
        self.assertEqual(anchors["PlannedAnchors"], 19)
        central, offset = anchors["Central"], anchors["OffCenter"]
        self.assertEqual(central["Anchors"], 3)
        self.assertEqual(offset["Anchors"], 16)
        self.assertEqual(anchors["All"]["Anchors"], 19)
        for entry in (central, offset, anchors["All"]):
            self.assertEqual(entry["MissingReference"], 0)
            self.assertEqual(entry["OtherOutcomeDifferences"], 0)
        # The single pixel escapes in the beam table but is captured here
        self.assertEqual(
            central["CaptureEscapeDisagreements"],
            {
                "BeamEscapedRayCaptured": 1,
                "BeamCapturedRayEscaped": 0,
                "Total": 1,
            },
        )
        self.assertEqual(offset["CaptureEscapeDisagreements"]["Total"], 0)
        self.assertEqual(
            anchors["All"]["CaptureEscapeDisagreements"]["Total"], 1
        )
        self.assertEqual(central["OutcomePairs"]["sky/captured"], 1)
        self.assertEqual(central["OutcomePairs"]["captured/captured"], 1)
        self.assertEqual(offset["OutcomePairs"]["captured/captured"], 4)
        # Central: only the refined pixel escapes in both, without tilt
        self.assertEqual(central["JointlyEscaped"], 1)
        self.assertLess(central["Conservative"]["Angle"]["Max"], 1e-12)
        self.assertEqual(
            central["Conservative"]["TimeDifference"]["MaxAbs"], 0.25
        )
        # Off-center: 4 disk corners and 8 refined samples, tilted; flags on
        # 3 + 3 refined samples, 1 with both
        self.assertEqual(offset["JointlyEscaped"], 12)
        self.assertEqual(
            offset["Flagged"],
            {
                "RayAmbiguous": 3,
                "RayGrazing": 3,
                "BeamAmbiguous": 0,
                "BeamGrazing": 0,
                "Any": 5,
            },
        )
        for variant, count in (("Inclusive", 12), ("Conservative", 7)):
            angle = offset[variant]["Angle"]
            self.assertEqual(angle["Count"], count)
            for key in ("Median", "RMS", "P95", "P99", "Max"):
                npt.assert_allclose(angle[key], tilt, rtol=1e-6, err_msg=key)
            self.assertIn(angle["WorstAnchor"]["RayIndex"], (disk, refined))
            times = offset[variant]["TimeDifference"]
            self.assertEqual(times["Count"], count)
            for key in ("SignedMean", "MedianAbs", "RMS", "P95Abs", "MaxAbs"):
                npt.assert_allclose(times[key], 0.25, rtol=1e-14, err_msg=key)
        # Reusing the results traces nothing
        report = execute_request(
            request, never_called, self.path("Reused"), cache=[prefix]
        )
        self.assertEqual(report.num_integrated, 0)
        self.assertEqual(report.num_copied, len(request.launches))

    def test_unavailable_derivatives_are_masked(self):
        arrays, metadata = flat_space_beams(
            (3, 3), extent=EXTENT, beam_valid=[True] * 4 + [False] + [True] * 4
        )
        image = render_beams(arrays, metadata, white_sky, 4, 8)
        self.assertTrue(image.masks["unavailable"][1, 1])
        self.assertTrue(image.masks["masked"][1, 1])
        diagnostics = beam_node_diagnostics(image, [4])
        npt.assert_array_equal(
            beam_outcomes(diagnostics.node_class), outcome("unavailable")
        )
        self.assertTrue(np.all(np.isnan(diagnostics.direction)))

    # 4. Convergence of the reconstruction on a smooth map
    def test_convergence_order(self):
        """A map with a quadratic term: the reconstruction error at fixed
        offsets in pixels scales as h^2 with the pixel scale h."""
        n0 = np.array([0.0, 0.0, 1.0])
        basis = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
        linear = np.array([[1.0, 0.3], [0.2, 0.8]])

        def exact(scale):
            def direction(ray, offsets):
                d = scale * offsets @ linear.T + scale**2 * np.stack(
                    [
                        0.5 * offsets[:, 0] ** 2,
                        0.7 * offsets[:, 0] * offsets[:, 1],
                    ],
                    axis=-1,
                )
                return sky_point(
                    np.repeat(n0[None], len(d), 0),
                    np.repeat(basis[None], len(d), 0),
                    d,
                )

            return direction

        maxima = []
        for scale in (1e-3, 5e-4, 2.5e-4):
            # One escaped sample at the pixel center with T = scale L in the
            # basis (x, y) at n0 = z (`oriented_source_basis`)
            arrays, metadata = synthetic_beams(
                (1, 1),
                n0[None],
                (scale * basis.T @ linear)[None],
                np.eye(2)[None],
            )
            metadata.update(
                TargetRadius=TARGET_RADIUS,
                EscapeRadius=np.nan,
                Epoch=0.0,
                AbsTol=1e-6,
            )
            # The test owns the exact quadratic map. Scope its identity to
            # this fixture without granting production reuse to "Synthetic".
            metadata["QuadraticScale"] = scale
            beam_set = BeamSet(complete_rows(arrays, arrays), metadata)
            selection = Selection()
            selection.add(0, "pixel")
            with self.assertRaisesRegex(ValueError, "reusable"):
                build_request(beam_set, selection, quadratures=[(4, 8)])
            expected = cache_key(metadata)
            with mock.patch(
                "spectre.RayTracer.ReadBeams.cache_reusable",
                side_effect=lambda data: cache_key(data) == expected,
            ):
                request = build_request(
                    beam_set, selection, quadratures=[(4, 8)]
                )
                prefix = self.path(f"Convergence{scale:g}")
                tracer = FakeReferenceTracer(
                    metadata=dict(metadata), direction=exact(scale)
                )
                execute_request(request, lambda: tracer, prefix)
            lookup = read_reference_files([prefix], request.ray_fingerprint)
            analysis = analyze_quadrature(
                request, 0, beam_set, lookup, {"smooth": smooth_sky}
            )
            maxima.append(analysis.parent_rows[0]["Angle"]["Max"])
        ratios = np.array(maxima[:-1]) / np.array(maxima[1:])
        npt.assert_allclose(ratios, 4.0, rtol=0.05)

    # 5. Transported footprints and thresholds
    def test_transported_footprints(self):
        rng = np.random.default_rng(3)
        n1 = np.array([0.0, 0.0, 1.0])
        e1 = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
        t1 = np.array([[2.0, 0.5], [0.1, 1.0]])
        for angle in (0.0, 0.7):
            rotation = np.array(
                [
                    [np.cos(angle), -np.sin(angle)],
                    [np.sin(angle), np.cos(angle)],
                ]
            )
            # Same footprint in a rotated tangent basis: zero difference
            value, flag = transported_footprint_difference(
                n1, e1, t1, n1, rotation @ e1, rotation @ t1
            )
            self.assertAlmostEqual(value, 0.0, delta=1e-14)
            self.assertEqual(flag, "coincident")
        # A neighbor direction, transported along the great circle
        axis = rng.normal(size=3)
        axis -= n1 * (axis @ n1)
        axis /= np.linalg.norm(axis)
        theta = 0.4
        u, ok = minimal_rotation(n1, n1 * np.cos(theta) + axis * np.sin(theta))
        self.assertEqual(ok, "ok")
        n2 = u @ n1
        npt.assert_allclose(n2, n1 * np.cos(theta) + axis * np.sin(theta))
        e2 = (u @ e1.T).T
        value, flag = transported_footprint_difference(n1, e1, t1, n2, e2, t1)
        self.assertAlmostEqual(value, 0.0, delta=1e-14)
        self.assertEqual(flag, "ok")
        # Parity reversal doesn't change C = T T^T
        reflect = np.diag([1.0, -1.0])
        value, _ = transported_footprint_difference(
            n1, e1, t1, n1, e1, t1 @ reflect
        )
        self.assertAlmostEqual(value, 0.0, delta=1e-14)
        # Known unequal shapes: C1 = diag(4, 1), C2 = diag(1, 1)
        value, _ = transported_footprint_difference(
            n1, e1, np.diag([2.0, 1.0]), n1, e1, np.eye(2)
        )
        npt.assert_allclose(value, 3.0 / np.sqrt(17.0), rtol=1e-15)
        # Antipodal, missing and zero maps
        self.assertEqual(
            transported_footprint_difference(n1, e1, t1, -n1, e1, t1)[1],
            "antipodal",
        )
        self.assertEqual(
            transported_footprint_difference(n1, e1, t1 * np.nan, n1, e1, t1)[
                1
            ],
            "missing",
        )
        self.assertEqual(
            transported_footprint_difference(
                n1, e1, np.zeros((2, 2)), n1, e1, np.zeros((2, 2))
            )[1],
            "zero_denominator",
        )

    def test_thresholds_and_quantiles(self):
        class Diagnostics:
            weights = np.array([1.0, 1.0, 2.0])
            node_class = np.array([[0, 0, 1], [1, 1, 1]])
            extent = np.array([[np.pi, 2.0 * np.pi, np.nan], [np.nan] * 3])

        stats = extrapolation_statistics(Diagnostics(), (np.pi, 2.0 * np.pi))
        # Strictly greater: D == threshold doesn't count
        npt.assert_array_equal(stats["ExceedanceFractions"][0], [0.25, 0.0])
        self.assertEqual(stats["MaxExtent"][0], 2.0 * np.pi)
        # Fully captured: zero exceedance, undefined maximum
        npt.assert_array_equal(stats["ExceedanceFractions"][1], [0.0, 0.0])
        self.assertTrue(np.isnan(stats["MaxExtent"][1]))
        values = np.array([3.0, 1.0, 2.0, 4.0])
        weights = np.array([1.0, 1.0, 1.0, 1.0])
        self.assertEqual(weighted_quantile(values, weights, 0.5), 2.0)
        self.assertEqual(weighted_quantile(values, weights, 0.51), 3.0)
        self.assertEqual(weighted_quantile(values, weights, 1.0), 4.0)
        self.assertTrue(np.isnan(weighted_quantile([], [], 0.5)))
        stats = angular_statistics([0.0, 2.0], [3.0, 1.0])
        self.assertEqual(stats["RMS"], 1.0)
        self.assertEqual(stats["Median"], 0.0)
        self.assertEqual(stats["Max"], 2.0)

    # 6. Staged execution, reuse and identities
    def test_paired_grids(self):
        from types import SimpleNamespace

        grids = []
        for n, complete, b, ray in [
            (2, [True, True, False], 1, 3),
            (4, [True, False, True], 4, 2),
        ]:
            values = dict(
                Complete=np.array(complete),
                FluxB=np.array([b, 20, 30]),
                FluxR=np.array([ray, 30, 50]),
            )
            grids.append(
                SimpleNamespace(
                    quadrature=(n, 2 * n),
                    flux={
                        v: {"white": values}
                        for v in (bridge.CONSERVATIVE, bridge.INCLUSIVE)
                    },
                )
            )
        (pair,) = bridge.cross_quadrature(grids)
        self.assertEqual(
            pair["Skies"]["white"],
            dict(Parents=1, BeamRelativeL2=0.75, RayRelativeL2=0.5),
        )

    def test_workflow(self):
        beam_set, files = self.frame(rounds=1)
        before = file_hashes(files)
        request, report = plan_validation(
            beam_set,
            quadratures=[(4, 8), (8, 16)],
            pixels=[(3, 4), (6, 4)],
            controls=["smooth", "shadow-boundary", "masked"],
            chunk_size=100,
        )
        key = request.cache_key + f"ReferenceSolver={bridge.REFERENCE_SOLVER}\n"
        with self.assertRaisesRegex(ValueError, "request frame"):
            bridge.check_beams_for_request(
                dataclasses.replace(request, frame=request.frame + 1), beam_set
            )
        self.assertEqual(request.ray_key, key)
        self.assertEqual(
            request.ray_fingerprint, hashlib.sha256(key.encode()).hexdigest()
        )
        self.assertEqual(
            bridge._metadata_json({"name": "x", "k": 3, "v": [1]}),
            {"name": "x", "k": 3.0},
        )
        for record in request.provenance["Files"]:
            with open(record["Path"], "rb") as file:
                self.assertEqual(
                    record["Sha256"], hashlib.sha256(file.read()).hexdigest()
                )
        self.assertEqual(report["Frame"]["Parents"], 117)
        lines = bridge.summarize_request(request, 2)
        self.assertIn(
            "Cache hits: 2, missing launches (to integrate):"
            f" {len(request.launches)-2}",
            lines,
        )
        self.assertIn(
            "Quadrature 4 x 8: "
            + str(len(request.parents) * 32)
            + " requested nodes",
            lines,
        )
        self.assertIn(
            "Frame: 117 parents,", bridge.summarize_plan_report(report)[0]
        )
        expected = sorted((p, q) for p in request.parents for q in range(32))
        npt.assert_equal(request.node_table(0)[:, [0, 2]], expected)
        parents = set(request.parents.tolist())
        self.assertIn(3 + 13 * 4, parents)
        self.assertIn(6 + 13 * 4, parents)
        # Shadow boundary is the mixed pixel at the disk
        controls = {c["Control"]: c for c in report["Controls"]}
        self.assertEqual(
            (
                controls["shadow-boundary"]["X"],
                controls["shadow-boundary"]["Y"],
            ),
            (6, 4),
        )
        self.assertEqual(len(request.nodes), len(parents) * (32 + 128))
        self.assertEqual(
            len(request.launches),
            len(
                {tuple(r) for r in request.nodes[:, [0, 3, 4]].tolist()}
                | {tuple(r) for r in request.anchors[:, [0, 2, 3]].tolist()}
            ),
        )
        request_file = self.path("Request.h5")
        write_request(request, request_file)
        self.assertEqual(
            read_request(request_file).request_digest, request.request_digest
        )
        with self.assertRaises(ValueError):
            write_request(request, request_file)
        # Tampering is detected
        tampered = self.path("Tampered.h5")
        shutil.copy(request_file, tampered)
        with h5py.File(tampered, "r+") as h5file:
            nodes = h5file["BeamValidationRequest/Nodes"]
            values = nodes[()]
            values[0, 3] = np.nextafter(values[0, 3], 1.0)
            nodes[...] = values
        with self.assertRaisesRegex(ValueError, "modified"):
            read_request(tampered)

        # Chunked execution with restart
        tracer = FakeReferenceTracer()
        prefix = self.path("Rays")
        report = execute_request(request, lambda: tracer, prefix, max_chunks=1)
        self.assertEqual(report.completed_chunks, [0])
        self.assertEqual(report.stopping_reason, "reached the work limit")
        self.assertEqual(tracer.num_rays, 100)
        # A partial file of an interrupted chunk is discarded
        with open(chunk_path(prefix, 1, partial=True), "w") as open_file:
            open_file.write("interrupted")
        report = execute_request(request, lambda: tracer, prefix)
        self.assertEqual(report.reused_chunks, [0])
        self.assertEqual(tracer.num_rays, len(request.launches))
        self.assertFalse(os.path.exists(chunk_path(prefix, 1, partial=True)))
        # Each launch was traced once
        self.assertEqual(len(set(tracer.launches)), len(request.launches))
        # The same as one uninterrupted run
        one_shot = self.path("OneShot")
        execute_request(request, FakeReferenceTracer, one_shot)
        for index in range(request.num_chunks):
            lhs = chunk_arrays(chunk_path(prefix, index))
            rhs = chunk_arrays(chunk_path(one_shot, index))
            for name in lhs:
                npt.assert_array_equal(lhs[name], rhs[name], err_msg=name)
        # Completed: nothing is traced again
        report = execute_request(request, never_called, prefix)
        self.assertEqual(report.num_integrated, 0)
        self.assertEqual(len(report.reused_chunks), request.num_chunks)

        # Offline analysis traces nothing and reproduces production
        lookup = read_reference_files([prefix], request.ray_fingerprint)
        summary, analyses = analyze_validation(
            request,
            beam_set,
            lookup,
            {"white": white_sky, "smooth": smooth_sky},
        )
        json.dumps(summary)
        for name, entry in summary["Quadratures"].items():
            for sky, check in entry["ProductionReplayCheck"].items():
                self.assertLess(
                    check["MaxRelDifference"], ROUNDOFF, (name, sky)
                )
            groups = entry["Groups"]
            self.assertIn("masked", groups)
            self.assertIn("control:smooth", groups)
            # Smooth flat-space map: the curvature of the perspective map
            # gives small (a few 1e-3 rad at 2 pixels) but measured errors
            angle = groups["control:smooth"]["Angle"]
            worst = groups["control:smooth"]["WorstNode"]
            self.assertEqual(worst["Alpha"], angle["Max"])
            self.assertEqual(worst["RayIndex"], worst["Y"] * 13 + worst["X"])
            self.assertGreater(angle["Max"], 0.0)
            self.assertLess(angle["Max"], 0.02)
        # Anchors: the same flat-space rays at the saved samples, central and
        # off-center, reported apart from the nodes
        anchors = summary["Anchors"]
        self.assertEqual(anchors["PlannedAnchors"], len(request.anchors))
        self.assertEqual(anchors["All"]["Anchors"], len(request.anchors))
        self.assertEqual(anchors["Central"]["Anchors"], len(request.parents))
        self.assertGreater(anchors["OffCenter"]["Anchors"], 0)
        self.assertEqual(
            anchors["Central"]["Anchors"] + anchors["OffCenter"]["Anchors"],
            anchors["All"]["Anchors"],
        )
        for subset in ("All", "Central", "OffCenter"):
            entry = anchors[subset]
            self.assertEqual(entry["MissingReference"], 0)
            self.assertEqual(entry["CaptureEscapeDisagreements"]["Total"], 0)
            self.assertEqual(entry["OtherOutcomeDifferences"], 0)
            self.assertEqual(entry["Flagged"]["Any"], 0)
            self.assertGreater(entry["JointlyEscaped"], 0)
            for variant in ("Conservative", "Inclusive"):
                self.assertLess(entry[variant]["Angle"]["Max"], 1e-12)
                self.assertEqual(
                    entry[variant]["TimeDifference"]["MaxAbs"], 0.0
                )
        self.assertTrue(summary["SameBeamsAsPlan"])
        paths = write_analysis(
            self.path("Analysis"), summary, analyses, write_nodes=True
        )
        for path in paths:
            self.assertTrue(os.path.exists(path))
        with self.assertRaises(ValueError):
            write_analysis(self.path("Analysis"), summary, analyses)

        # Partial results are reported only on request
        partial = read_reference_files(
            [chunk_path(prefix, 0)], request.ray_fingerprint
        )
        with self.assertRaisesRegex(ValueError, "no reference result"):
            analyze_validation(request, beam_set, partial, {"white": white_sky})
        summary, _ = analyze_validation(
            request, beam_set, partial, {"white": white_sky}, allow_partial=True
        )
        groups = summary["Quadratures"]["8x16"]["Groups"]
        self.assertGreater(groups["all"]["ParentsWithMissingWeight"], 0)

        # Changing the beam batches (and the sky) at identical launches
        # reuses every reference ray
        baseline, _ = self.frame(rounds=0, name="Baseline")
        selection = Selection()
        for parent in request.parents:
            selection.add(int(parent), "same")
        same_launches = build_request(
            baseline, selection, quadratures=[(4, 8), (8, 16)], anchors=False
        )
        report = execute_request(
            same_launches, never_called, self.path("Reused"), cache=[prefix]
        )
        self.assertEqual(report.num_integrated, 0)
        self.assertEqual(report.num_copied, len(same_launches.launches))

        # An offset that differs in the last bit is a different launch
        launches = request.launches[:1].copy()
        launches[0, 1] = np.nextafter(launches[0, 1], 10.0)
        found, _ = lookup.get(launches)
        self.assertFalse(found[0])

        # Duplicates with other results are rejected
        arrays = chunk_arrays(chunk_path(prefix, 0))
        arrays["SkyDirection"] = arrays["SkyDirection"][::-1].copy()
        write_reference_chunk(
            self.path("Other_reference_chunk00000.h5"),
            request.ray_key,
            0,
            arrays,
        )
        with self.assertRaisesRegex(ValueError, "different results"):
            read_reference_files(
                [prefix, self.path("Other")], request.ray_fingerprint
            )
        # Modified chunk files are rejected
        modified = self.path("Modified_reference_chunk00000.h5")
        shutil.copy(chunk_path(prefix, 0), modified)
        with h5py.File(modified, "r+") as h5file:
            h5file["ReferenceRays/Time"][0] = 1.0
        with self.assertRaisesRegex(ValueError, "digest"):
            read_reference_chunk(modified)
        # A chunk of another request under the same prefix is rejected
        selection = Selection()
        selection.add(0, "other")
        other = build_request(beam_set, selection, chunk_size=100)
        with self.assertRaisesRegex(ValueError, "another request"):
            execute_request(other, never_called, prefix)
        self.assertEqual(file_hashes(files), before)

        header = (
            "ReferenceLaunches v1"
            f" {len(request.launches)}\n{request.ray_fingerprint}\n"
        )
        table = np.where(request.launches == 0, 0.0, request.launches).astype(
            "<f8"
        )
        self.assertEqual(
            request.launch_digest,
            hashlib.sha256(header.encode() + table.tobytes()).hexdigest(),
        )

    def test_identity_checks(self):
        beam_set, _ = self.frame(rounds=0)
        selection = Selection()
        selection.add(20, "pixel")
        request = build_request(beam_set, selection, quadratures=[(2, 4)])
        # A different camera is rejected before anything is traced
        moved = FakeReferenceTracer(
            metadata=flat_metadata({"CameraPositionX": 1.0})
        )
        with self.assertRaisesRegex(ValueError, "CameraPositionX"):
            execute_request(request, lambda: moved, self.path("Moved"))
        self.assertEqual(moved.num_calls, 0)
        # Another target radius
        target = FakeReferenceTracer(
            metadata=flat_metadata({"TargetRadius": 50.0})
        )
        with self.assertRaisesRegex(ValueError, "TargetRadius"):
            check_live_configuration(request, target.metadata())
        # A numerical background must be identified specifically
        unidentified = flat_metadata(
            {"Background": "NumericData", "CacheReusable": 0.0}
        )
        with self.assertRaisesRegex(ValueError, "identified"):
            check_live_configuration(request, unidentified)
        other_dataset = flat_metadata({"Background": "NumericData(BBH_v4)"})
        with self.assertRaisesRegex(ValueError, "identified"):
            check_live_configuration(request, other_dataset)
        unreusable = BeamSet(
            beam_set.arrays, dict(beam_set.metadata, CacheReusable=0.0)
        )
        with self.assertRaisesRegex(ValueError, "reusable"):
            build_request(unreusable, selection)
        self.assertFalse(os.path.exists(chunk_path(self.path("Moved"), 0)))
        # A competing escape radius is reported in the cost summary
        self.assertFalse(
            any("WARNING" in line for line in summarize_request(request))
        )
        competing = dataclasses.replace(
            request, metadata=dict(request.metadata, EscapeRadius=50.0)
        )
        self.assertTrue(
            any(
                line.startswith("WARNING")
                for line in summarize_request(competing)
            )
        )

    def test_controls_are_deterministic(self):
        beam_set, _ = self.frame(rounds=1)
        # The production 8 x 16 quadrature: its nodes near the axes reach the
        # captured axis samples of the disk pixel, so that pixel is mixed. At
        # 4 x 8 every node is nearest to an escaped corner sample.
        image = render_beams(beam_set.arrays, beam_set.metadata, white_sky)
        names = ["smooth", "texture-transition", "parity-change", "mixed"]
        names += ["captured", "elongated", "masked"]
        first = select_controls(image, names)
        second = select_controls(image, names)
        self.assertEqual(first, second)
        by_name = {c["Control"]: c for c in first}
        self.assertEqual(by_name["shadow-boundary"]["RayIndex"], 6 + 13 * 4)
        # No fully captured pixel and no parity change in flat space
        self.assertIsNone(by_name["captured"]["RayIndex"])
        self.assertIsNone(by_name["parity-change"]["RayIndex"])
        self.assertTrue(
            image.masks["masked"].reshape(-1)[by_name["masked"]["RayIndex"]]
        )

    def test_cli_offline(self):
        _, files = self.frame(rounds=1)
        before = file_hashes(files)
        runner = CliRunner()
        beam_args = sum((["--replay-beams", f] for f in files), [])
        result = runner.invoke(
            validate_beams_command,
            ["plan"]
            + beam_args
            + ["--pixel", "3", "4", "--control", "mixed"]
            + ["--quadrature", "4", "8"],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, result.output)
        self.assertFalse(os.path.exists(self.path("Request.h5")))
        request_file = self.path("Request.h5")
        result = runner.invoke(
            validate_beams_command,
            ["plan"]
            + beam_args
            + ["--pixel", "3", "4", "--control", "mixed"]
            + ["--quadrature", "4", "8", "--request-file", request_file]
            + ["--report", self.path("Report.json")],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, result.output)
        request = read_request(request_file)
        execute_request(request, FakeReferenceTracer, self.path("Rays"))
        result = runner.invoke(
            validate_beams_command,
            ["analyze", request_file]
            + beam_args
            + ["--reference", self.path("Rays"), "--sky", "checker"]
            + ["-o", self.path("Analysis"), "--write-nodes"],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, result.output)
        with open(self.path("Analysis_summary.json")) as open_file:
            summary = json.load(open_file)
        self.assertEqual(summary["Skies"], ["checker"])
        self.assertEqual(file_hashes(files), before)


class TestKerrBeamValidation(unittest.TestCase):
    """A small real integration in Kerr-Schild, end to end with the CLI."""

    # No pixel center is captured (the shadow radius at r = 30 M is about
    # 10 deg, the pixel centers are at least 14 deg off axis), so no pixel
    # needs subdivision and the selected parent is unmasked
    SCENE = [
        "--resolution",
        "4",
        "4",
        "--fov",
        "90",
        "--distance",
        "30",
        "--num-threads",
        "1",
    ]

    @classmethod
    def setUpClass(cls):
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamValidationKerr"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def invoke(self, command, args, succeed=True):
        result = CliRunner().invoke(command, args, catch_exceptions=False)
        if succeed:
            self.assertEqual(result.exit_code, 0, msg=result.output)
        else:
            self.assertNotEqual(result.exit_code, 0, msg=result.output)
        return result

    def test_end_to_end(self):
        beams = self.path("Beam")
        self.invoke(
            render_black_hole_command,
            ["--beams", "--beam-refinements", "0", "-o", beams]
            + ["--escape-radius", "60"]
            + self.SCENE,
        )
        beam_file = beams + "_beams.h5"
        before = file_hashes([beam_file])
        request_file = self.path("Request.h5")
        # Planning traces nothing
        with mock.patch.object(
            ray_tracer, "KerrSchild", side_effect=AssertionError("traced")
        ):
            self.invoke(
                validate_beams_command,
                ["plan", "--replay-beams", beam_file, "--pixel", "1", "1"]
                + ["--quadrature", "2", "4", "--request-file", request_file],
            )
        # A different spin is rejected before tracing
        result = self.invoke(
            validate_beams_command,
            ["trace", request_file, "-o", self.path("Spin"), "--spin", "0.3"]
            + self.SCENE,
            succeed=False,
        )
        self.assertIn("Spin", result.output)
        self.assertFalse(os.path.exists(chunk_path(self.path("Spin"), 0)))
        rays = self.path("Rays")
        self.invoke(
            validate_beams_command,
            ["trace", request_file, "-o", rays] + self.SCENE,
        )
        # Tracing again reuses the chunks
        with mock.patch.object(
            ray_tracer,
            "trace_reference_rays",
            side_effect=AssertionError("traced"),
        ):
            self.invoke(
                validate_beams_command,
                ["trace", request_file, "-o", rays] + self.SCENE,
            )
        self.invoke(
            validate_beams_command,
            ["analyze", request_file, "--replay-beams", beam_file]
            + ["--reference", rays, "-o", self.path("Analysis")],
        )
        with open(self.path("Analysis_summary.json")) as open_file:
            summary = json.load(open_file)
        # The beams' central rays and ordinary rays at the same launches
        # agree to the integration tolerance
        anchors = summary["Anchors"]["All"]
        self.assertEqual(anchors["Anchors"], 1)
        self.assertEqual(anchors["MissingReference"], 0)
        self.assertEqual(anchors["CaptureEscapeDisagreements"]["Total"], 0)
        self.assertEqual(anchors["JointlyEscaped"], 1)
        self.assertLess(anchors["Inclusive"]["Angle"]["Max"], 1e-4)
        self.assertLess(anchors["Conservative"]["Angle"]["Max"], 1e-4)
        # The node comparison covers the unmasked parent
        group = summary["Quadratures"]["2x4"]["Groups"]["all"]
        self.assertEqual(group["Parents"], 1)
        self.assertGreater(group["Angle"]["Count"], 0)
        for entry in summary["Quadratures"].values():
            for check in entry["ProductionReplayCheck"].values():
                self.assertLess(check["MaxRelDifference"], ROUNDOFF)
        self.assertEqual(file_hashes([beam_file]), before)


class TestRayCommands(unittest.TestCase):
    def test_registration(self):
        import click

        from spectre.__main__ import Cli
        from spectre.Visualization.BeamCalibration import (
            calibrate_beam_refinement_command,
        )
        from spectre.Visualization.BeamNeighbors import (
            compare_beam_neighbors_command,
        )
        from spectre.Visualization.BeamRepair import study_beam_repair_command
        from spectre.Visualization.RenderBlackHole import (
            render_black_hole_command,
        )

        target = mock.Mock(spec=[])

        decorated = bridge._with(
            [click.option("--first"), click.option("--second")]
        )(target)
        self.assertEqual(
            [p.name for p in decorated.__click_params__], ["second", "first"]
        )
        options = bridge._scene_options(target).__click_params__
        self.assertIn("spin", [p.name for p in options])
        cli = Cli()
        names = cli.list_commands(None)
        for name, command in {
            "calibrate-beam-refinement": calibrate_beam_refinement_command,
            "compare-beam-neighbors": compare_beam_neighbors_command,
            "render-black-hole": render_black_hole_command,
            "study-beam-repair": study_beam_repair_command,
            "validate-beams": validate_beams_command,
        }.items():
            self.assertEqual(names.count(name), 1)
            self.assertIs(cli.get_command(None, name), command)
            help_result = CliRunner().invoke(command, ["--help"])
            self.assertEqual(help_result.exit_code, 0, help_result.output)
            self.assertIn("Usage:", help_result.output)
            for subcommand in getattr(command, "commands", {}):
                result = CliRunner().invoke(command, [subcommand, "--help"])
                self.assertEqual(result.exit_code, 0, result.output)
                self.assertIn(subcommand, result.output)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    unittest.main(verbosity=2)
