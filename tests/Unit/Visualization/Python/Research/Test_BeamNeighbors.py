# Distributed under the MIT License.
# See LICENSE.txt for details.

import contextlib
import dataclasses
import hashlib
import json
import math
import os
import shutil
import unittest
from types import SimpleNamespace
from unittest import mock

import h5py
import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
import spectre.Visualization.BeamNeighbors as neighbors
import spectre.Visualization.BeamValidation as beam_validation
from spectre.Informer import unit_test_build_path
from spectre.RayTracer.ReadBeams import ARRAYS, LEGEND, cache_key
from spectre.Visualization.BeamNeighbors import (
    CONSISTENCY_STATUS,
    CONTROL_TOLERANCE,
    MASK_REASONS,
    NEAREST,
    PRODUCTION,
    RESIDUAL_BINS,
    UNCERTAIN_OUTCOME,
    _relative_error,
    bin_codes,
    binned_node_errors,
    binned_parent_errors,
    binned_weights,
    categorical_node_errors,
    check_bin_closure,
    check_consistency_residuals,
    compare_beam_neighbors_command,
    compare_neighbors,
    flux_change,
    frame_geometry_summary,
    frame_index,
    local_consistency,
    nearest_owners,
    paired_angles,
    predict_nodes,
    projection_wraps,
    study_geometry,
    variant_outcomes,
    visibility_changes,
    weight_totals,
    write_study,
)
from spectre.Visualization.BeamRefinement import (
    load_beams,
    partition_ranks,
    trace_and_refine,
)
from spectre.Visualization.BeamValidation import (
    CAPTURED_OUTCOME,
    CONSERVATIVE,
    INCLUSIVE,
    SKY,
    Selection,
    beam_outcomes,
    build_request,
    compare_nodes,
    execute_request,
    read_reference_files,
    read_request,
    smooth_sky,
    validate_beams_command,
    white_sky,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    SAMPLE_CLASSES,
    flat_space_beams,
    quadrature_nodes,
    render_beams,
    synthetic_beams,
)

TARGET_RADIUS = 100.0
RESOLUTION = (13, 9)
EXTENT = (40.0, 30.0)
# Captured disk (continuous pixel coordinates right, down, and radius)
BLOB = (6.5, 4.5, 0.4)
ROUNDOFF = 1e-13
ESCAPED_CLASS = SAMPLE_CLASSES.index("escaped")
FAILED_CLASS = SAMPLE_CLASSES.index("failed")


# ---------------------------------------------------------------------------
# Fixtures (as in Test_BeamValidation)
# ---------------------------------------------------------------------------


def complete_rows(arrays, geometry):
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


def flat_metadata(batch=0, rank=0, num_ranks=1, samples=0):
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

    def metadata(self):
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
    n = np.asarray(n, dtype=float)
    angle = np.broadcast_to(np.asarray(angle, dtype=float), len(n))
    tangent = np.cross([0.0, 0.0, 1.0], n)
    tangent /= np.linalg.norm(tangent, axis=-1, keepdims=True)
    return (
        np.cos(angle)[:, np.newaxis] * n
        + np.sin(angle)[:, np.newaxis] * tangent
    )


class FakeReferenceTracer:
    """Exact flat-space reference rays with the captured disk, optionally
    tilted or with every crossing flagged ambiguous."""

    def __init__(self, tilt=None, flag_all=False):
        self.tilt = tilt
        self.flag_all = flag_all
        # Counters that `execute_request` reports
        self.num_calls = 0
        self.num_probes = 0

    def metadata(self):
        self.num_probes += 1
        return flat_metadata()

    def trace(self, ray_indices, pixel_offsets):
        self.num_calls += 1
        ray = np.asarray(ray_indices).astype(np.int64)
        offsets = np.asarray(pixel_offsets, dtype=float).reshape(-1, 2)
        geometry, _ = flat_space_beams(
            RESOLUTION, extent=EXTENT, ray_index=ray, pixel_offset=offsets
        )
        n = geometry["SkyDirection"]
        if self.tilt is not None:
            n = tilt_directions(n, self.tilt)
        captured = in_blob(ray, offsets)
        crossed = ~captured
        state = np.full((len(ray), 7), np.nan)
        state[crossed, :3] = TARGET_RADIUS * n[crossed]
        state[crossed, 3:6] = -n[crossed]
        state[crossed, 6] = 0.0
        return {
            "RayStatus": np.where(captured, CAPTURED, ESCAPED).astype(np.int32),
            "DegeneratePole": np.zeros(len(ray), dtype=bool),
            "Crossed": crossed,
            "Ambiguous": crossed & self.flag_all,
            "Grazing": np.zeros(len(ray), dtype=bool),
            "LaunchEnergy": np.ones(len(ray)),
            "Time": np.where(crossed, TARGET_RADIUS, np.nan),
            "State": state,
            "SkyDirection": np.where(crossed[:, None], n, np.nan),
            "LaunchDirection": n,
        }


def file_hashes(paths):
    result = {}
    for path in paths:
        with open(path, "rb") as open_file:
            result[path] = hashlib.sha256(open_file.read()).hexdigest()
    return result


@contextlib.contextmanager
def no_tracing():
    """Every entry point that could integrate a ray or initialize a
    background raises."""

    def refuse(*args, **kwargs):
        raise AssertionError("The neighbor study must not trace.")

    with contextlib.ExitStack() as stack:
        for name in (
            "trace_reference_rays",
            "trace_beams",
            "initialize",
            "ReferenceRayTracer",
        ):
            if hasattr(ray_tracer, name):
                stack.enter_context(
                    mock.patch.object(ray_tracer, name, side_effect=refuse)
                )
        for name in ("ReferenceRayTracer", "execute_request"):
            stack.enter_context(
                mock.patch.object(beam_validation, name, side_effect=refuse)
            )
        yield


def synthetic_frame(
    resolution,
    ray_index,
    pixel_offset,
    ray_status=None,
    projection="perspective",
    extent=EXTENT,
    sample_id=None,
    quadrature=(4, 8),
):
    """Flat-space beams with the given samples, rendered with a white sky,
    and the frame index."""
    arrays, metadata = flat_space_beams(
        resolution,
        projection=projection,
        extent=extent,
        ray_index=ray_index,
        pixel_offset=pixel_offset,
        sample_id=sample_id,
        ray_status=ray_status,
        beam_valid=(
            None if ray_status is None else np.asarray(ray_status) == ESCAPED
        ),
    )
    image = render_beams(arrays, metadata, white_sky, *quadrature)
    return arrays, metadata, image, frame_index(image)


def random_frame(rng, resolution, projection="perspective", extent=EXTENT):
    """Every pixel has a (possibly displaced) first sample; some pixels have
    up to three more at random offsets, and some samples are captured or
    failed."""
    nx, ny = resolution
    num_pixels = nx * ny
    displaced = rng.random(num_pixels) < 0.4
    first = np.where(
        displaced[:, None],
        rng.uniform(-0.45, 0.45, size=(num_pixels, 2)),
        0.0,
    )
    extra_pixels = rng.choice(num_pixels, size=num_pixels // 4, replace=False)
    extra_counts = rng.integers(1, 4, size=len(extra_pixels))
    extra_rays = np.repeat(extra_pixels, extra_counts)
    extra_offsets = rng.uniform(-0.5, 0.5, size=(len(extra_rays), 2))
    ray_index = np.concatenate([np.arange(num_pixels), extra_rays])
    offsets = np.concatenate([first, extra_offsets])
    status = np.full(len(ray_index), ESCAPED)
    draw = rng.random(len(ray_index))
    status[draw < 0.1] = CAPTURED
    status[(draw >= 0.1) & (draw < 0.13)] = FAILED
    return synthetic_frame(
        resolution,
        ray_index,
        offsets,
        ray_status=status,
        projection=projection,
        extent=extent,
    )


def brute_force_owner(index, parent, node):
    """The nearest saved sample by a plain loop over every row, with the
    documented tie rule and the same floating-point operations."""
    rows = index.rows
    nx = index.resolution[0]
    column, line = parent % nx, parent // nx
    best = None
    for row in range(len(rows["RayIndex"])):
        ray = int(rows["RayIndex"][row])
        offset = rows["PixelOffset"][row]
        base_x = node[0] - offset[0]
        base_y = node[1] - offset[1]
        shift_x = float(column - ray % nx)
        dx = base_x + shift_x
        if index.wrap:
            for period in (-nx, nx):
                alternative = base_x + (shift_x + period)
                if abs(alternative) < abs(dx):
                    dx = alternative
        dy = base_y + float(line - ray // nx)
        key = (
            dx * dx + dy * dy,
            ray != parent,
            ray,
            int(rows["SampleId"][row]),
        )
        if best is None or key < best[0]:
            best = (key, row)
    return best[1], best[0][0]


def tangent_frame(n_list, sky_jacobians, ray_status=None, offsets=None):
    """A 1-row frame of single samples with given n and S and A = I."""
    num = len(n_list)
    arrays, metadata = synthetic_beams(
        (num, 1),
        np.asarray(n_list, dtype=float),
        np.asarray(sky_jacobians, dtype=float),
        np.repeat(np.eye(2)[np.newaxis], num, axis=0),
        pixel_offset=offsets,
        ray_status=ray_status,
    )
    image = render_beams(arrays, metadata, white_sky, 4, 8)
    return image, frame_index(image)


def scaled_identity_jacobian(scale):
    # With n = z the oriented basis is (x, y), so J = scale I
    return scale * np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


class TestBeamNeighbors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamNeighbors"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    # 1. Owners
    def test_summary_fields(self):
        import hashlib
        from types import SimpleNamespace

        self.assertEqual(
            neighbors.mask_names(21),
            ["failed", "unavailable", "needs_subdivision"],
        )
        x = [1.0, 3.0, np.nan]
        self.assertEqual(neighbors._finite_mean(x), 2.0)
        self.assertEqual(neighbors._finite_max(x), 3.0)
        self.assertEqual(
            neighbors._weighted_summary(x, [1, 4, 20]),
            dict(Count=2, Median=3, P95=3, Max=3),
        )
        npt.assert_equal(
            neighbors._equal_directions([x, x], [x, [1.0, 3.0, 0.0]]),
            [True, False],
        )
        self.assertEqual(
            neighbors._digest({"x": np.array([7])}),
            hashlib.sha256(
                b"BeamNeighborGeometry v1\nx (1,)\n" + (7).to_bytes(8, "little")
            ).hexdigest(),
        )
        own = SimpleNamespace(
            visibility_conflict=[True, False], outcome=np.array([1, 0])
        )
        npt.assert_equal(
            neighbors.variant_outcomes(own, neighbors.INCLUSIVE), [1, 0]
        )
        npt.assert_equal(
            neighbors.variant_outcomes(own, neighbors.CONSERVATIVE),
            [neighbors.UNCERTAIN_OUTCOME, 0],
        )
        e = dict(Error=[2], Relative=[np.nan])
        row = neighbors._worst_entry(
            0, [11], 4, e, dict(Error=[1], Relative=[0.5]), "white"
        )
        self.assertEqual(
            row,
            dict(
                RayIndex=11,
                X=3,
                Y=2,
                Sky="white",
                ErrorProduction=2,
                ErrorNearest=1,
                RelativeErrorProduction=None,
                RelativeErrorNearest=0.5,
            ),
        )

    def test_common_support(self):
        # The last two nodes are lost and gained respectively.
        result = neighbors.paired_angles(
            [1, 3, 2, 4],
            [[1, 1, 1, 0]],
            [[1.0, 3.0, 2.0, np.nan]],
            [[1, 1, 0, 1]],
            [[2.0, 0.0, np.nan, 3.0]],
        )
        self.assertAlmostEqual(result["Production"]["RMS"], np.sqrt(7))
        self.assertAlmostEqual(result["Nearest"]["RMS"], 1.0)
        self.assertEqual(result["LostWeightFractionSum"], 0.2)
        self.assertEqual(result["GainedWeightFractionSum"], 0.4)
        self.assertEqual(result["WeightFractionSum"], 0.4)
        edge = 1.0e-5
        npt.assert_equal(
            neighbors.bin_codes(
                [edge, np.nextafter(edge, np.inf), 1.0e-4, np.nan],
                [0, edge, 1.0e-4, np.inf],
            ),
            [0, 1, 1, 3],
        )

    def test_replay_residual(self):
        # Parent 1 averages 1 and 3 with weights 3:1. Parent 0 is masked.
        geometry = SimpleNamespace(
            parents=np.array([1, 0]),
            production=SimpleNamespace(
                direction=np.array(
                    [
                        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                        [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
                    ]
                )
            ),
            weights=np.array([3.0, 1.0]),
            solid_angle=np.array([2.0, 1.0]),
        )
        image = SimpleNamespace(
            pixel_solid_angle=np.ones((1, 2)),
            linear=np.array([[[50.0], [4.0]]]),
            masks={"masked": np.array([[True, False]])},
        )
        result = neighbors.production_replay_check(
            geometry,
            {"r": image},
            {"r": lambda directions: directions[:, 0] + 3 * directions[:, 1]},
        )
        self.assertEqual(
            result["r"],
            dict(Parents=1, MaxAbsDifference=1.0, MaxRelDifference=0.25),
        )

    def test_brute_force_oracle(self):
        rng = np.random.default_rng(7)
        nodes, _ = quadrature_nodes(4, 8, 2.0)
        for projection, extent in (
            ("perspective", EXTENT),
            ("spherical", (360.0, 60.0)),
        ):
            _, _, image, index = random_frame(
                rng, (9, 7), projection=projection, extent=extent
            )
            self.assertEqual(index.wrap, projection == "spherical")
            parents = np.array([0, 4, 8, 22, 31, 40, 54, 62])
            production = nearest_owners(index, parents, nodes)
            nearest = nearest_owners(
                index, parents, nodes, production["Distance2"]
            )
            for p, parent in enumerate(parents):
                for q, node in enumerate(nodes):
                    row, distance2 = brute_force_owner(index, parent, node)
                    self.assertEqual(
                        nearest["Row"][p, q], row, (projection, parent, q)
                    )
                    self.assertEqual(nearest["Distance2"][p, q], distance2)
            self.assertTrue(
                np.all(nearest["Distance2"] <= production["Distance2"])
            )

    def test_shuffled_rows_and_files(self):
        rng = np.random.default_rng(8)
        arrays, metadata, image, index = random_frame(rng, (9, 7))
        parents = np.arange(63)
        reference = study_geometry(image, index, parents)
        order = rng.permutation(len(arrays["RayIndex"]))
        shuffled = {
            name: np.asarray(values)[order] for name, values in arrays.items()
        }
        image2 = render_beams(shuffled, metadata, white_sky, 4, 8)
        again = study_geometry(image2, frame_index(image2), parents)
        self.assertEqual(again.digest, reference.digest)
        # Beam files in another order
        _, files = trace_and_refine(
            FakeBeamTracer(), 1, beam_file_prefix=self.path("Frame_beams")
        )
        digests = []
        for ordered in (files, list(reversed(files))):
            beam_set = load_beams(ordered)
            image = render_beams(
                beam_set.arrays, beam_set.metadata, white_sky, 4, 8
            )
            digests.append(
                study_geometry(
                    image, frame_index(image), np.arange(13 * 9)
                ).digest
            )
        self.assertEqual(digests[0], digests[1])

    def test_ties(self):
        # Five central samples in a row; column 3 is captured
        status = [ESCAPED, ESCAPED, ESCAPED, CAPTURED, ESCAPED]
        _, _, _, index = synthetic_frame(
            (5, 1), np.arange(5), np.zeros((5, 2)), ray_status=status
        )
        nodes = np.array([[0.5, 0.0], [1.5, 0.0], [-0.5, 0.0]])
        production = nearest_owners(index, [1], nodes)
        nearest = nearest_owners(index, [1], nodes, production["Distance2"])
        ray = index.rows["RayIndex"][nearest["Row"][0]]
        # Target and neighbor tie: the target wins
        self.assertEqual(ray[0], 1)
        self.assertEqual(nearest["TieCount"][0, 0], 2)
        self.assertFalse(nearest["TieConflict"][0, 0])
        # Two other parents tie: the smaller RayIndex wins, and the other
        # class (captured) is a conflict
        self.assertEqual(ray[1], 2)
        self.assertEqual(nearest["TieCount"][0, 1], 2)
        self.assertTrue(nearest["TieConflict"][0, 1])
        # Left: the target ties with column 0
        self.assertEqual(ray[2], 1)
        # Same-parent ties go to the smaller SampleId
        _, _, _, index = synthetic_frame(
            (1, 1),
            [0, 0],
            [[0.25, 0.0], [-0.25, 0.0]],
            sample_id=[5, 2],
        )
        node = np.array([[0.0, 0.1]])
        owner = nearest_owners(index, [0], node, np.array([[10.0]]))
        self.assertEqual(index.rows["SampleId"][owner["Row"][0, 0]], 2)
        self.assertEqual(owner["TieCount"][0, 0], 2)

    def test_coincident_positions(self):
        # Pixel 0 at x = 0.5 (escaped), pixel 1 at x = 0.5 (captured)
        _, _, image, index = synthetic_frame(
            (3, 1),
            [0, 1, 2],
            [[0.5, 0.0], [-0.5, 0.0], [0.0, 0.0]],
            ray_status=[ESCAPED, CAPTURED, ESCAPED],
        )
        nodes = np.array([[0.5, 0.0]])
        production = nearest_owners(index, [0], nodes)
        nearest = nearest_owners(index, [0], nodes, production["Distance2"])
        self.assertEqual(index.rows["RayIndex"][nearest["Row"][0, 0]], 0)
        self.assertEqual(nearest["Distance2"][0, 0], 0.0)
        self.assertEqual(nearest["CoincidentCount"][0, 0], 1)
        self.assertTrue(nearest["CoincidentContradiction"][0, 0])
        # Escaped and captured at the same launch: a visibility conflict,
        # which production (own pixel only) can't see here
        self.assertTrue(nearest["CoincidentVisibilityConflict"][0, 0])
        self.assertFalse(production["CoincidentVisibilityConflict"][0, 0])
        # Conservative: every node owned by that sample is uncertain;
        # inclusive: the owner's outcome
        geometry = study_geometry(image, index, [0])
        owners = geometry.nearest
        conflict = owners.visibility_conflict
        self.assertTrue(np.any(conflict))
        # Owners at x = 0.5: pixel 0's sample, or pixel 1's coincident one
        # where roundoff in |delta|^2 makes it the nearest
        npt.assert_array_equal(conflict, np.isin(owners.ray_index, [0, 1]))
        conservative = variant_outcomes(owners, CONSERVATIVE)
        npt.assert_array_equal(conservative[conflict], UNCERTAIN_OUTCOME)
        npt.assert_array_equal(
            conservative[~conflict], owners.outcome[~conflict]
        )
        npt.assert_array_equal(
            variant_outcomes(owners, INCLUSIVE), owners.outcome
        )
        self.assertFalse(np.any(geometry.production.visibility_conflict))
        sky = np.full(owners.outcome.shape, SKY)
        result = compare_nodes(
            geometry.weights,
            conservative,
            owners.direction,
            sky,
            owners.direction,
            geometry.solid_angle,
        )
        fraction = np.sum(geometry.weights[conflict[0]]) / np.sum(
            geometry.weights
        )
        npt.assert_allclose(
            result["UncertainVisibilityWeight"][0], fraction, rtol=1e-14
        )
        self.assertFalse(result["Complete"][0])
        self.assertFalse(np.any(result["JointValid"][conflict]))

    def test_winner_two_parents_away(self):
        # Displaced samples: pixel 3 at x = 3.45 and pixel 4 at x = 3.55
        offsets = np.zeros((6, 2))
        offsets[3, 0] = 0.45
        offsets[4, 0] = -0.45
        _, _, _, index = synthetic_frame((6, 1), np.arange(6), offsets)
        nodes = np.array([[1.6, 0.0]])
        production = nearest_owners(index, [2], nodes)
        nearest = nearest_owners(index, [2], nodes, production["Distance2"])
        self.assertEqual(index.rows["RayIndex"][nearest["Row"][0, 0]], 4)
        npt.assert_allclose(nearest["Delta"][0, 0], [0.05, 0.0], atol=1e-14)
        npt.assert_allclose(production["Distance2"][0, 0], 1.6**2)

    def test_seam_oracle(self):
        offsets = np.zeros((24, 2))
        offsets[15, 0] = 0.375
        _, _, _, index = synthetic_frame(
            (8, 3),
            np.arange(24),
            offsets,
            projection="spherical",
            extent=(360.0, 60.0),
        )
        nodes = np.array([[-0.375, 0], [-0.3125, 0], [0.875, 0]])
        parents = [8, 15]
        local = nearest_owners(index, parents, nodes)
        result = nearest_owners(index, parents, nodes, local["Distance2"])
        for p, parent in enumerate(parents):
            for q, node in enumerate(nodes):
                row, d2 = brute_force_owner(index, parent, node)
                self.assertEqual(result["Row"][p, q], row)
                self.assertEqual(result["Distance2"][p, q], d2)
        self.assertEqual(result["TieCount"][0, 1], 2)
        self.assertEqual(index.rows["RayIndex"][result["Row"][0, 0]], 15)

    def test_edges_and_periodic_seam(self):
        # Spherical over 360 degrees: periodic horizontally only
        _, _, image, index = synthetic_frame(
            (12, 5),
            np.arange(60),
            np.zeros((60, 2)),
            projection="spherical",
            extent=(360.0, 60.0),
        )
        self.assertTrue(index.wrap)
        parent = 2 * 12
        nodes = np.array([[-1.2, 0.0], [0.0, -1.3]])
        production = nearest_owners(index, [parent, 5], nodes)
        nearest = nearest_owners(
            index, [parent, 5], nodes, production["Distance2"]
        )
        rays = index.rows["RayIndex"][nearest["Row"]]
        # Across the seam: the last column of the same line
        self.assertEqual(rays[0, 0], 2 * 12 + 11)
        npt.assert_allclose(nearest["Delta"][0, 0], [-0.2, 0.0], atol=1e-14)
        # Never vertically: line 0 keeps its own sample above the frame
        self.assertEqual(rays[1, 1], 5)
        geometry = study_geometry(image, index, [parent, 0])
        x = geometry.nodes[:, 0]
        npt.assert_array_equal(geometry.across_seam[0], x < -0.5)
        self.assertFalse(np.any(geometry.outside_frame[0]))
        npt.assert_array_equal(
            geometry.outside_frame[1], geometry.nodes[:, 1] < -0.5
        )
        # Perspective: nodes beyond the edges are flagged and keep their
        # true positions
        _, _, image, index = synthetic_frame(
            (5, 4), np.arange(20), np.zeros((20, 2))
        )
        geometry = study_geometry(image, index, [0])
        outside = (geometry.nodes[:, 0] < -0.5) | (geometry.nodes[:, 1] < -0.5)
        npt.assert_array_equal(geometry.outside_frame[0], outside)
        self.assertFalse(np.any(geometry.across_seam))
        npt.assert_array_equal(
            geometry.nearest.delta[0],
            geometry.nodes
            - geometry.nearest.owner_offset[0]
            + np.stack(
                [
                    -(geometry.nearest.ray_index[0] % 5).astype(float),
                    -(geometry.nearest.ray_index[0] // 5).astype(float),
                ],
                axis=-1,
            ),
        )

    def test_projections(self):
        self.assertFalse(
            projection_wraps({"Projection": "Perspective(OpeningAngle)"})
        )
        spherical = {
            "Projection": "Spherical(AngularExtent)",
            "ProjectionParameter0": 360.0,
            "ProjectionParameter1": 120.0,
        }
        self.assertTrue(projection_wraps(spherical))
        self.assertFalse(
            projection_wraps(dict(spherical, ProjectionParameter0=180.0))
        )
        with self.assertRaisesRegex(ValueError, "pole"):
            projection_wraps(dict(spherical, ProjectionParameter1=180.0))
        with self.assertRaisesRegex(ValueError, "isn't supported"):
            projection_wraps({"Projection": "Fisheye(Angle)"})

    # 2. Predictions
    def test_prediction_on_great_circle(self):
        scale = 4.0
        _, index = tangent_frame(
            [[0.0, 0.0, 1.0]], [scaled_identity_jacobian(scale)]
        )
        delta = np.array([[[0.0, 0.0], [0.3, 0.0], [2.0, 0.0], [1e-10, 0.0]]])
        owner = np.zeros((1, 4), dtype=np.int64)
        node_class, displacement, extent, direction = predict_nodes(
            index, owner, delta
        )
        npt.assert_array_equal(node_class, ESCAPED_CLASS)
        npt.assert_allclose(extent[0], scale * delta[0, :, 0], rtol=1e-15)
        # D is not reduced modulo 2 pi
        self.assertGreater(extent[0, 2], 2.0 * np.pi)
        exact = np.stack(
            [np.sin(extent[0]), np.zeros(4), np.cos(extent[0])], axis=-1
        )
        npt.assert_allclose(direction[0], exact, atol=1e-14)
        # Zero displacement: exactly n (the sinc limit)
        npt.assert_array_equal(direction[0, 0], [0.0, 0.0, 1.0])
        npt.assert_allclose(direction[0, 3], [4e-10, 0.0, 1.0], atol=1e-20)

    def test_captured_and_invalid_winners(self):
        for status, expected in (
            (CAPTURED, CAPTURED_OUTCOME),
            (FAILED, beam_outcomes(np.array([FAILED_CLASS]))[0]),
        ):
            _, _, image, index = synthetic_frame(
                (3, 1),
                np.arange(3),
                np.zeros((3, 2)),
                ray_status=[ESCAPED, status, ESCAPED],
            )
            geometry = study_geometry(image, index, [0])
            nearest = geometry.nearest
            # The nodes nearer to pixel 1 take its status, never a farther
            # escaped sample
            x = geometry.nodes[:, 0]
            near_one = (x > 0.5) & (x < 1.5)
            self.assertTrue(np.any(near_one))
            npt.assert_array_equal(nearest.ray_index[0, near_one], 1)
            npt.assert_array_equal(nearest.outcome[0, near_one], expected)
            self.assertTrue(np.all(np.isnan(nearest.direction[0, near_one])))
            self.assertTrue(np.all(np.isnan(nearest.extent[0, near_one])))
            # The target keeps its own production masks; the donor's are
            # recorded
            self.assertEqual(
                bool(geometry.target_mask[0]),
                bool(image.masks["masked"].reshape(-1)[0]),
            )
            if status == FAILED:
                failed_bit = 1 << MASK_REASONS.index("failed")
                self.assertTrue(
                    np.all(nearest.donor_mask[0, near_one] & failed_bit)
                )
            npt.assert_array_equal(geometry.production.ray_index[0], 0)

    def test_masks_of_targets_and_donors(self):
        _, files = trace_and_refine(
            FakeBeamTracer(), 0, beam_file_prefix=self.path("Frame_beams")
        )
        beam_set = load_beams(files)
        image = render_beams(
            beam_set.arrays, beam_set.metadata, white_sky, 4, 8
        )
        index = frame_index(image)
        parents = np.arange(13 * 9)
        geometry = study_geometry(image, index, parents)
        codes = np.zeros(13 * 9, dtype=np.int64)
        for bit, name in enumerate(MASK_REASONS):
            codes[image.masks[name].reshape(-1)] |= 1 << bit
        npt.assert_array_equal(geometry.target_mask, codes)
        npt.assert_array_equal(
            geometry.target_mask != 0, image.masks["masked"].reshape(-1)
        )
        nearest = geometry.nearest
        npt.assert_array_equal(nearest.donor_mask, codes[nearest.ray_index])
        # Donors waiting for subdivision lend their sample's status
        pending = (
            nearest.donor_mask >> MASK_REASONS.index("needs_subdivision")
        ) & 1
        donor = nearest.ray_index != parents[:, None]
        self.assertTrue(np.any((pending == 1) & donor))
        npt.assert_array_equal(
            nearest.outcome, beam_outcomes(index.classes[nearest.owner_row])
        )

    def test_unchanged_owners_and_invariant(self):
        rng = np.random.default_rng(9)
        _, _, image, index = random_frame(rng, (9, 7))
        geometry = study_geometry(image, index, np.arange(63))
        checks = geometry.checks
        self.assertEqual(checks["ProductionOwnerCheck"]["Mismatches"], 0)
        self.assertEqual(checks["DistanceInvariant"]["Violations"], 0)
        self.assertTrue(
            np.all(geometry.nearest.distance2 <= geometry.production.distance2)
        )
        snap = neighbors._nearest_snapshot(
            geometry.nearest, geometry.weights, np.ones(63)
        )
        other_snap = dict(snap, white_flux=snap["white_flux"] + 1)
        self.assertFalse(neighbors._same_snapshot(snap, other_snap))
        coverage = (
            np.isfinite(geometry.nearest.direction[:, :, 0])
            @ geometry.weights
            / sum(geometry.weights)
        )
        npt.assert_allclose(snap["white_flux"][:, 0], coverage, atol=1e-14)
        self.assertGreater(checks["UnchangedOwners"]["Nodes"], 0)
        self.assertLessEqual(
            checks["UnchangedOwners"]["MaxAngleToProduction"], ROUNDOFF
        )
        same = geometry.nearest.owner_row == geometry.production.owner_row
        npt.assert_allclose(
            geometry.nearest.direction[same],
            geometry.production.direction[same],
            atol=ROUNDOFF,
            rtol=0.0,
        )
        self.assertTrue(checks["ConsistencyLeavesNearestUnchanged"])
        # The consistency settings never change B
        other = study_geometry(
            image, index, np.arange(63), num_neighbors=1, neighbor_radius=0.3
        )
        for name in ("owner_row", "delta", "direction", "outcome", "extent"):
            npt.assert_array_equal(
                getattr(other.nearest, name), getattr(geometry.nearest, name)
            )

    def test_distant_rows_leave_results_unchanged(self):
        nx, ny = 20, 5
        base = np.arange(nx * ny)
        offsets = np.zeros((nx * ny, 2))
        _, _, image, index = synthetic_frame((nx, ny), base, offsets)
        parents = np.array([0, 1, 2, 21, 42])
        reference = study_geometry(image, index, parents)
        far = np.array([18, 19, 39, 59, 79, 99])
        _, _, image2, index2 = synthetic_frame(
            (nx, ny),
            np.concatenate([base, far]),
            np.concatenate([offsets, np.full((len(far), 2), 0.25)]),
        )
        again = study_geometry(image2, index2, parents)
        for name in ("ray_index", "sample_id", "delta", "direction"):
            npt.assert_array_equal(
                getattr(again.nearest, name), getattr(reference.nearest, name)
            )
        npt.assert_array_equal(again.residual_max, reference.residual_max)
        npt.assert_array_equal(again.solid_angle, reference.solid_angle)

    def test_nearest_can_improve_and_worsen(self):
        # Flat space: a nearer owner extrapolates less
        _, _, image, index = synthetic_frame(
            (9, 7), np.arange(63), np.zeros((63, 2))
        )
        parents = np.array([30, 31, 32])
        geometry = study_geometry(image, index, parents)
        nodes = geometry.nodes
        exact, _ = flat_space_beams(
            (9, 7),
            extent=EXTENT,
            ray_index=np.repeat(parents, len(nodes)),
            pixel_offset=np.tile(nodes, (len(parents), 1)),
        )
        exact = exact["SkyDirection"].reshape(len(parents), len(nodes), 3)
        error_a = beam_validation.angle_between(
            geometry.production.direction, exact
        )
        error_b = beam_validation.angle_between(
            geometry.nearest.direction, exact
        )
        changed = geometry.nearest.owner_row != geometry.production.owner_row
        self.assertTrue(np.any(changed))
        self.assertLess(
            np.sqrt(np.mean(error_b**2)), np.sqrt(np.mean(error_a**2))
        )
        # A wrong donor direction makes B worse where it owns the nodes
        arrays, metadata = flat_space_beams(
            (9, 7), extent=EXTENT, ray_index=np.arange(63)
        )
        arrays["SkyDirection"] = np.array(arrays["SkyDirection"])
        arrays["SkyDirection"][32] = tilt_directions(
            arrays["SkyDirection"][32:33], 0.2
        )[0]
        image = render_beams(arrays, metadata, white_sky, 4, 8)
        geometry = study_geometry(image, frame_index(image), [31])
        owned = geometry.nearest.ray_index[0] == 32
        self.assertTrue(np.any(owned))
        error_a = beam_validation.angle_between(
            geometry.production.direction[0], exact[1]
        )
        error_b = beam_validation.angle_between(
            geometry.nearest.direction[0], exact[1]
        )
        self.assertTrue(np.all(error_b[owned] > error_a[owned]))

    # 3. Local consistency
    def test_directed_residuals(self):
        a, c = 0.1, 0.2
        b = a
        n_s = [0.0, 0.0, 1.0]
        n_t = [np.sin(b), 0.0, np.cos(b)]
        # At n_t the oriented basis is e_1 = y, e_2 = (-cos b, 0, sin b), so
        # this S gives J = [[0, c], [-c, 0]]: a step of one pixel to the left
        # moves by c along e_2, towards n_s
        s_t = np.array([[c * np.cos(b), 0.0], [0.0, c], [-c * np.sin(b), 0.0]])
        _, index = tangent_frame([n_s, n_t], [scaled_identity_jacobian(a), s_t])
        consistency = local_consistency(index, [0, 1], radius=1.0)
        npt.assert_equal(consistency.position([1, 0, 1]), [1, 0, 1])
        with self.assertRaisesRegex(ValueError, "without a consistency"):
            consistency.position([2])
        npt.assert_array_equal(
            consistency.status, CONSISTENCY_STATUS.index("ok")
        )
        pairs = consistency.pairs
        self.assertEqual(len(pairs["OwnerRow"]), 2)
        first = np.nonzero(pairs["OwnerRow"] == 0)[0][0]
        second = np.nonzero(pairs["OwnerRow"] == 1)[0][0]
        # s predicts t exactly; t overshoots s by c - b = 0.1
        self.assertLess(pairs["EpsilonForward"][first], 1e-15)
        npt.assert_allclose(pairs["EpsilonReverse"][first], c - b, rtol=1e-12)
        npt.assert_allclose(pairs["EpsilonForward"][second], c - b, rtol=1e-12)
        self.assertLess(pairs["EpsilonReverse"][second], 1e-15)
        npt.assert_allclose(pairs["EpsilonPair"], c - b, rtol=1e-12)
        npt.assert_allclose(pairs["ExtentForward"][first], a, rtol=1e-15)
        npt.assert_allclose(pairs["ExtentReverse"][first], c, rtol=1e-15)
        npt.assert_allclose(pairs["Distance"], 1.0)
        npt.assert_allclose(consistency.residual_max, c - b, rtol=1e-12)
        # No neighbor within the radius: undefined, not perfect
        isolated = local_consistency(index, [0, 1], radius=0.5)
        npt.assert_array_equal(
            isolated.status, CONSISTENCY_STATUS.index("no_neighbors")
        )
        self.assertTrue(np.all(np.isnan(isolated.residual_max)))

    def test_consistency_classes(self):
        z = [0.0, 0.0, 1.0]
        jacobian = scaled_identity_jacobian(0.01)
        for status, owner_status, field in (
            (CAPTURED, "captured_owner", "num_opposite"),
            (FAILED, "invalid_owner", "num_invalid"),
        ):
            _, index = tangent_frame(
                [z, z], [jacobian, jacobian], ray_status=[ESCAPED, status]
            )
            consistency = local_consistency(index, [0, 1])
            npt.assert_array_equal(
                consistency.status,
                [
                    CONSISTENCY_STATUS.index("no_angular_pairs"),
                    CONSISTENCY_STATUS.index(owner_status),
                ],
            )
            self.assertTrue(np.all(np.isnan(consistency.residual_max)))
            self.assertEqual(getattr(consistency, field)[0], 1)
            if status == CAPTURED:
                self.assertEqual(consistency.nearest_opposite[0], 1.0)
            else:
                self.assertTrue(np.isnan(consistency.nearest_opposite[0]))
        # Coincident positions are excluded and duplicates are skipped:
        # pixel 0 at x = 0.5, pixel 1 at 0.5 (coincident) and 1.25, pixel 2
        # at 1.25 (duplicate)
        _, _, _, index = synthetic_frame(
            (3, 1),
            [0, 1, 1, 2],
            [[0.5, 0.0], [-0.5, 0.0], [0.25, 0.0], [-0.75, 0.0]],
        )
        consistency = local_consistency(index, [0])
        self.assertEqual(consistency.num_coincident[0], 1)
        self.assertEqual(consistency.num_duplicate_positions[0], 1)
        self.assertEqual(consistency.num_neighbors[0], 1)
        neighbor = consistency.pairs["NeighborRow"][0]
        self.assertEqual(index.rows["RayIndex"][neighbor], 1)
        self.assertEqual(index.rows["SampleId"][neighbor], 1)
        npt.assert_allclose(consistency.pairs["Distance"], 0.75)
        with self.assertRaises(ValueError):
            local_consistency(index, [0], num_neighbors=0)
        with self.assertRaises(ValueError):
            local_consistency(index, [0], radius=0.0)

    def test_undefined_statuses(self):
        """Every status other than 'ok' has a NaN residual, which lands in
        the undefined bin, and nothing else does."""
        z = [0.0, 0.0, 1.0]
        jacobian = scaled_identity_jacobian(0.01)
        ok_code = CONSISTENCY_STATUS.index("ok")
        results = []
        for ray_status, radius in (
            # Both 'ok'
            ([ESCAPED, ESCAPED], 1.0),
            # 'no_angular_pairs' and 'captured_owner'
            ([ESCAPED, CAPTURED], 1.0),
            # 'no_angular_pairs' and 'invalid_owner'
            ([ESCAPED, FAILED], 1.0),
            # Both 'no_neighbors'
            ([ESCAPED, ESCAPED], 0.5),
        ):
            _, index = tangent_frame(
                [z, z], [jacobian, jacobian], ray_status=ray_status
            )
            consistency = local_consistency(index, [0, 1], radius=radius)
            check_consistency_residuals(consistency)
            results.append(consistency)
        status = np.concatenate([c.status for c in results])
        self.assertEqual(set(status), set(range(len(CONSISTENCY_STATUS))))
        undefined_code = len(RESIDUAL_BINS) - 1
        for name in ("residual_min", "residual_median", "residual_max"):
            values = np.concatenate([getattr(c, name) for c in results])
            npt.assert_array_equal(np.isnan(values), status != ok_code)
            self.assertTrue(np.all(values[status == ok_code] >= 0.0))
            codes = bin_codes(values, RESIDUAL_BINS)
            npt.assert_array_equal(
                codes == undefined_code, status != ok_code, err_msg=name
            )
        # The undefined bin is the sum of the non-'ok' statuses
        residual = np.concatenate([c.residual_max for c in results])
        num = len(residual)
        weights = np.full(num, 1.0 / num)
        arguments = (
            weights,
            np.zeros(num),
            np.ones(num, dtype=bool),
            np.zeros(num, dtype=bool),
            np.zeros(num, dtype=bool),
        )
        owners = np.arange(num)
        bins = binned_node_errors(
            residual, *arguments, RESIDUAL_BINS, owners=owners
        )
        by_status = categorical_node_errors(
            status, CONSISTENCY_STATUS, *arguments, owners=owners
        )
        for code, name in enumerate(CONSISTENCY_STATUS):
            self.assertEqual(
                by_status[name]["Nodes"], int(np.sum(status == code)), name
            )
        self.assertEqual(
            bins[-1]["Nodes"],
            sum(by_status[name]["Nodes"] for name in CONSISTENCY_STATUS[1:]),
        )
        self.assertEqual(bins[-1]["Owners"], int(np.sum(status != ok_code)))
        self.assertAlmostEqual(
            bins[-1]["WeightFractionSum"]
            + by_status["ok"]["WeightFractionSum"],
            1.0,
            delta=ROUNDOFF,
        )
        with self.assertRaisesRegex(ValueError, "outside the 5 categories"):
            categorical_node_errors(
                np.full(num, len(CONSISTENCY_STATUS)),
                CONSISTENCY_STATUS,
                *arguments,
            )
        # Broken invariants are rejected
        ok, captured = results[0], results[1]
        for broken, message in (
            (
                dataclasses.replace(ok, residual_max=-ok.residual_max),
                "negative residual_max",
            ),
            (
                dataclasses.replace(ok, residual_median=np.full(2, -np.inf)),
                "negative residual_median",
            ),
            (
                dataclasses.replace(ok, residual_min=np.full(2, np.nan)),
                "2 'ok' owner",
            ),
            (
                dataclasses.replace(ok, residual_max=np.full(2, np.inf)),
                "2 'ok' owner",
            ),
            (
                dataclasses.replace(
                    captured, residual_max=np.array([np.nan, 0.1])
                ),
                "1 other owner",
            ),
            (
                dataclasses.replace(ok, status=np.array([0, 9])),
                "unknown consistency status",
            ),
        ):
            with self.assertRaisesRegex(ValueError, message):
                check_consistency_residuals(broken)

    # 4. Scoring helpers
    def test_bin_boundaries(self):
        """Edges, zero, +inf and NaN each land in exactly one bin, the same
        for every binning function, and invalid values are rejected."""
        edges = RESIDUAL_BINS
        num_bins = len(edges) - 1
        finite_edges = [edge for edge in edges if np.isfinite(edge)]
        values, expected = [], []
        for i, edge in enumerate(finite_edges):
            # An edge closes the bin below it (the first edge opens bin 0)
            values.append(edge)
            expected.append(max(i - 1, 0))
            values.append(np.nextafter(edge, np.inf))
            expected.append(i)
            if i > 0:
                values.append(np.nextafter(edge, -np.inf))
                expected.append(i - 1)
        values += [0.0, -0.0, np.inf, 1e300, np.nan]
        expected += [0, 0, num_bins - 1, num_bins - 1, num_bins]
        values, expected = np.array(values), np.array(expected)
        npt.assert_array_equal(bin_codes(values, edges), expected)
        npt.assert_array_equal(
            bin_codes(values.reshape(-1, 1), edges), expected.reshape(-1, 1)
        )
        # The binning functions agree with the codes
        num = len(values)
        rng = np.random.default_rng(3)
        weights = rng.uniform(0.1, 1.0, num)
        weights /= np.sum(weights)
        owners = np.arange(num) % 5
        arguments = (
            weights,
            np.zeros(num),
            np.ones(num, dtype=bool),
            np.zeros(num, dtype=bool),
            np.zeros(num, dtype=bool),
        )
        node_bins = binned_node_errors(values, *arguments, edges, owners=owners)
        weight_bins = binned_weights(values, weights, owners, edges)
        parent_bins = binned_parent_errors(
            values, np.zeros(num), {"white": np.zeros(num)}, edges
        )
        for bins in (node_bins, weight_bins, parent_bins):
            self.assertEqual(len(bins), num_bins + 1)
            self.assertEqual(bins[0]["Low"], edges[0])
            self.assertEqual(bins[num_bins - 1]["High"], np.inf)
            self.assertIsNone(bins[-1]["Low"])
            self.assertIsNone(bins[-1]["High"])
        for code in range(num_bins + 1):
            inside = expected == code
            self.assertEqual(node_bins[code]["Nodes"], int(np.sum(inside)))
            self.assertEqual(parent_bins[code]["Parents"], int(np.sum(inside)))
            for bins in (node_bins, weight_bins):
                self.assertEqual(bins[code]["Nodes"], int(np.sum(inside)))
                self.assertEqual(
                    bins[code]["Owners"], len(np.unique(owners[inside]))
                )
                self.assertEqual(
                    bins[code]["WeightFractionSum"],
                    float(np.sum(weights[inside])),
                )
        self.assertNotIn(
            "Owners", binned_node_errors(values, *arguments, edges)[0]
        )
        self.assertAlmostEqual(
            math.fsum(entry["WeightFractionSum"] for entry in node_bins),
            1.0,
            delta=ROUNDOFF,
        )
        # Negative values and -inf are below every bin; finite values above
        # a finite last edge are outside every bin
        for bad in (-1e-300, -0.5, -np.inf, np.nextafter(0.0, -1.0)):
            with self.assertRaisesRegex(ValueError, "below the first bin edge"):
                bin_codes([0.1, bad], edges)
            with self.assertRaisesRegex(ValueError, "consistency residual"):
                binned_node_errors(
                    [bad],
                    [1.0],
                    [0.0],
                    [True],
                    [False],
                    [False],
                    edges,
                    name="consistency residual",
                )
        for bad in (np.inf, np.nextafter(1.0, 2.0)):
            with self.assertRaisesRegex(ValueError, "above the last bin edge"):
                bin_codes([0.5, bad], (0.0, 1.0))
        self.assertEqual(bin_codes([1.0], (0.0, 1.0))[0], 0)
        for bad_edges in (
            (0.0,),
            (0.0, 0.0, 1.0),
            (1.0, 0.0),
            (-np.inf, 0.0),
            (0.0, np.nan),
        ):
            with self.assertRaisesRegex(ValueError, "Bin edges"):
                bin_codes([0.5], bad_edges)
        # Closure checks
        bins = [
            {"Nodes": 1, "WeightFractionSum": 0.25},
            {"Nodes": 2, "WeightFractionSum": 0.75},
        ]
        self.assertEqual(check_bin_closure(bins, 3, 1.0), 0.0)
        self.assertEqual(check_bin_closure(bins, 3), 0.0)
        with self.assertRaisesRegex(ValueError, "hold 3 of 4 values"):
            check_bin_closure(bins, 4, 1.0)
        with self.assertRaisesRegex(ValueError, "weight fraction"):
            check_bin_closure(bins, 3, 1.0 + 1e-9)
        with self.assertRaisesRegex(ValueError, "weight fraction"):
            check_bin_closure(
                bins + [{"Nodes": 0, "WeightFractionSum": np.nan}], 3, 1.0
            )
        # Normalized Gaussian weights of 3 parents add up to 3
        parent_weights = rng.uniform(0.1, 1.0, 7)
        fractions = np.tile(parent_weights / np.sum(parent_weights), 3)
        totals = weight_totals(3, fractions, np.arange(21) % 4)
        self.assertEqual(totals["Parents"], 3)
        self.assertEqual(totals["Nodes"], 21)
        self.assertEqual(totals["Owners"], 4)
        self.assertLessEqual(totals["ClosureError"], ROUNDOFF)
        with self.assertRaisesRegex(ValueError, "add up to"):
            weight_totals(3, fractions * (1.0 + 1e-9), np.arange(21))
        with self.assertRaisesRegex(ValueError, "add up to"):
            weight_totals(4, fractions, np.arange(21))

    def test_smooth_weight_conservation(self):
        """One sample at every pixel center: each owner far enough from the
        edges owns exactly one parent's worth of normalized weight, the
        translation invariance behind 'weight = owner count'."""
        nx, ny = 9, 9
        num = nx * ny
        _, _, image, index = synthetic_frame(
            (nx, ny), np.arange(num), np.zeros((num, 2))
        )
        with no_tracing():
            geometry = study_geometry(image, index, np.arange(num))
            summary = frame_geometry_summary(image, index)
        fractions = np.broadcast_to(
            geometry.weights / np.sum(geometry.weights),
            geometry.nearest.owner_row.shape,
        )
        owned = np.bincount(
            geometry.nearest.owner_row.reshape(-1),
            weights=fractions.reshape(-1),
            minlength=num,
        )
        self.assertAlmostEqual(math.fsum(owned), num, delta=ROUNDOFF * num)
        # Node q of P goes to the center nearest X_P + p_q, which is at most
        # 'margin' pixels away along each axis
        margin = int(np.floor(np.max(np.abs(geometry.nodes)) + 0.5))
        ray = index.rows["RayIndex"]
        x, y = ray % nx, ray // nx
        interior = (
            (x >= margin)
            & (x <= nx - 1 - margin)
            & (y >= margin)
            & (y <= ny - 1 - margin)
        )
        self.assertGreater(int(np.sum(interior)), 0)
        npt.assert_allclose(owned[interior], 1.0, rtol=0.0, atol=ROUNDOFF)
        # The frame-wide totals close
        totals = summary["Consistency"]["UnmaskedNodeTotals"]
        bins = summary["Consistency"]["UnmaskedNodeWeightByResidualMax"]
        self.assertEqual(totals["Parents"], num - summary["MaskedParents"])
        self.assertEqual(
            totals["Nodes"], totals["Parents"] * len(geometry.weights)
        )
        self.assertEqual(totals["BinnedNodes"], totals["Nodes"])
        self.assertEqual(totals["BinnedOwners"], totals["Owners"])
        self.assertLessEqual(totals["ClosureError"], ROUNDOFF * num)
        self.assertAlmostEqual(
            totals["BinnedWeightFractionSum"],
            totals["WeightFractionSum"],
            delta=ROUNDOFF * num,
        )
        self.assertEqual(sum(entry["Nodes"] for entry in bins), totals["Nodes"])

    def test_scoring_helpers(self):
        failed = beam_outcomes(np.array([FAILED_CLASS]))[0]
        a = np.array([SKY, CAPTURED_OUTCOME, SKY, SKY, CAPTURED_OUTCOME])
        b = np.array(
            [CAPTURED_OUTCOME, CAPTURED_OUTCOME, CAPTURED_OUTCOME, failed]
            + [CAPTURED_OUTCOME]
        )
        r = np.array([CAPTURED_OUTCOME, SKY, SKY, SKY, CAPTURED_OUTCOME])
        changes = visibility_changes(np.ones(5), a, b, r)
        self.assertAlmostEqual(changes["CommonKnownWeight"], 0.8)
        self.assertAlmostEqual(changes["CorrectedWeight"], 0.2)
        self.assertAlmostEqual(changes["NewlyMisclassifiedWeight"], 0.2)
        self.assertAlmostEqual(changes["StillWrongWeight"], 0.2)
        # Paired support: both methods normalized by the common weight
        weights = np.array([1.0, 2.0, 3.0, 4.0])
        paired = paired_angles(
            weights,
            [[True, True, False, True]],
            [[0.1, 0.2, np.nan, 0.4]],
            [[True, False, True, True]],
            [[0.3, np.nan, 0.5, 0.1]],
        )
        self.assertEqual(paired["Nodes"], 2)
        self.assertAlmostEqual(paired["WeightFractionSum"], 0.5)
        self.assertAlmostEqual(
            paired[PRODUCTION]["RMS"],
            np.sqrt((0.1 * 0.01 + 0.4 * 0.16) / 0.5),
        )
        self.assertAlmostEqual(
            paired[NEAREST]["RMS"], np.sqrt((0.1 * 0.09 + 0.4 * 0.01) / 0.5)
        )
        self.assertAlmostEqual(paired["GainedWeightFractionSum"], 0.3)
        self.assertAlmostEqual(paired["LostWeightFractionSum"], 0.2)
        # Empty joint sky
        empty = paired_angles(
            weights,
            [[False] * 4],
            [[np.nan] * 4],
            [[False] * 4],
            [[np.nan] * 4],
        )
        self.assertEqual(empty["Nodes"], 0)
        self.assertIsNone(empty[PRODUCTION]["RMS"])
        self.assertIsNone(empty[NEAREST]["Max"])
        # Zero reference flux: undefined relative error
        self.assertIsNone(_relative_error([0.1, 0.0, 0.0], [0.0, 0.0, 0.0]))
        self.assertAlmostEqual(_relative_error([3.0, 4.0], [0.0, 10.0]), 0.5)
        self.assertEqual(
            flux_change(
                [True, True, True, True, False, False],
                [True, True, True, False, True, False],
                [1.0, 1.0, 1.0, 1.0, np.nan, np.nan],
                [0.5, 2.0, 0.5, np.nan, 1.0, np.nan],
                [False, False, True, False, False, False],
            ),
            [
                "improved",
                "worsened",
                "unchanged",
                "newly_incomplete",
                "newly_complete",
                "incomplete",
            ],
        )

    # 5. Study against reference rays
    def request_and_rays(self, rounds=1):
        beam_set_files = trace_and_refine(
            FakeBeamTracer(), rounds, beam_file_prefix=self.path("Beam_beams")
        )[1]
        beam_set = load_beams(beam_set_files)
        selection = Selection()
        for parent, label in (
            (6 + 13 * 4, "blob"),
            (4 + 13 * 4, "shadow"),
            (7 + 13 * 4, "shadow"),
            (0, "edge"),
            (10 + 13 * 2, "control"),
        ):
            selection.add(parent, label)
        request = build_request(beam_set, selection, quadratures=[(4, 8)])
        return beam_set, beam_set_files, request

    def rays(self, request, prefix, **tracer_options):
        execute_request(
            request, lambda: FakeReferenceTracer(**tracer_options), prefix
        )
        return read_reference_files([prefix], request.ray_fingerprint)

    def test_study(self):
        beam_set, files, request = self.request_and_rays()
        lookup = self.rays(request, self.path("Rays"))
        tilted = self.rays(request, self.path("Tilted"), tilt=0.05)
        flagged = self.rays(request, self.path("Flagged"), flag_all=True)
        skies = {"white": white_sky, "smooth": smooth_sky}
        before = file_hashes(files)
        with no_tracing():
            summary, studies = compare_neighbors(
                request, beam_set, lookup, skies
            )
            summary_tilted, studies_tilted = compare_neighbors(
                request, beam_set, tilted, skies
            )
            summary_flagged, studies_flagged = compare_neighbors(
                request, beam_set, flagged, skies
            )
        self.assertEqual(file_hashes(files), before)
        self.assertEqual(summary["Integrations"], 0)
        checks = summary["Quadratures"]["4x8"]["Checks"]
        lines = neighbors.comparison_table(summary, studies)
        self.assertEqual(lines[3], "Quadrature 4x8")
        self.assertEqual(lines[5].split()[9:11], ["-", "-"])
        study = studies[0]
        geom = study.geometry
        counts = []
        for row in study.parent_rows:
            donors = row["Geometry"]["Donors"]
            fractions = [d["WeightFraction"] for d in donors]
            self.assertEqual(fractions, sorted(fractions, reverse=True))
            self.assertAlmostEqual(
                sum(fractions), row["Geometry"]["DonorParentWeight"]
            )
            counts.append(len(donors))
        self.assertGreater(max(counts), 1)
        npt.assert_equal(
            neighbors._relative_errors([[3.0, 4.0]], [[0.0, 2.0]]), [2.5]
        )
        npt.assert_equal(neighbors._error_norm([[3.0, 4.0]]), [5.0])
        first = neighbors._group_geometry(
            geom, np.arange(len(geom.parents)) == 0
        )
        changed = geom.nearest.owner_row[0] != geom.production.owner_row[0]
        self.assertAlmostEqual(
            first["OwnerChangeWeightFractionSum"],
            sum(w for flag, w in zip(changed, geom.weights) if flag)
            / sum(geom.weights),
        )
        for replay in checks["ProductionReplayCheck"].values():
            self.assertLessEqual(replay["MaxRelDifference"], CONTROL_TOLERANCE)
        self.assertEqual(checks["ProductionOwnerCheck"]["Mismatches"], 0)
        self.assertEqual(checks["DistanceInvariant"]["Violations"], 0)
        self.assertTrue(checks["ConsistencyLeavesNearestUnchanged"])
        for method in (PRODUCTION, NEAREST):
            self.assertLessEqual(checks["WhiteSkyIdentity"][method], ROUNDOFF)
            self.assertLessEqual(checks["VisibilityClosure"][method], ROUNDOFF)
        self.assertEqual(
            checks["ReferenceLaunches"]["Found"],
            checks["ReferenceLaunches"]["Nodes"],
        )
        # Reference independence: the geometry is identical
        digest = checks["GeometryDigest"]
        for other in (summary_tilted, summary_flagged):
            self.assertEqual(
                other["Quadratures"]["4x8"]["Checks"]["GeometryDigest"], digest
            )
        for name, values in studies[0].node_data.items():
            if name.startswith(("Production/Alpha", "Nearest/Alpha", "Ray")):
                continue
            npt.assert_array_equal(
                studies_tilted[0].node_data[name], values, err_msg=name
            )
        # ... but the references are used for scoring
        group = summary["Quadratures"]["4x8"]["Groups"]["all"]
        group_tilted = summary_tilted["Quadratures"]["4x8"]["Groups"]["all"]
        self.assertGreater(
            group_tilted["Angle"][PRODUCTION]["RMS"],
            group["Angle"][PRODUCTION]["RMS"],
        )
        # B extrapolates less: smaller angles on the paired support
        paired = group["PairedAngle"]
        self.assertGreater(paired["Nodes"], 0)
        self.assertLess(paired[NEAREST]["RMS"], paired[PRODUCTION]["RMS"])
        # Both methods use the target's solid angle and keep its mask
        for row in studies[0].parent_rows:
            for method in (PRODUCTION, NEAREST):
                metrics = row[method]
                if not metrics["Complete"]:
                    continue
                npt.assert_allclose(
                    metrics["Flux"]["white"]["Flux"],
                    row["SolidAngle"] * metrics["FB"],
                    rtol=ROUNDOFF,
                )
            for term in ("Flux", "ReferenceFlux"):
                self.assertIn(term, row[NEAREST]["Flux"]["smooth"])
        flux = group["Flux"]["white"]
        classes = {
            (row["X"], min(row["Y"], 8 - row["Y"]))
            for row in studies[0].parent_rows
            if row[PRODUCTION]["Complete"] and row[NEAREST]["Complete"]
        }
        self.assertEqual(flux["MirrorClasses"]["Classes"], len(classes))
        for method in (PRODUCTION, NEAREST):
            residual = flux["DecompositionResidual"][method]
            if residual is not None:
                self.assertLessEqual(residual, 1e-15)
        self.assertEqual(sum(flux["Changes"].values()), group["Parents"])
        # Denominators reconstruct the means (P5B: mean over all members)
        for method in (PRODUCTION, NEAREST):
            denominators = group["DisagreementDenominators"][method]
            self.assertEqual(denominators["Parents"], group["Parents"])
            npt.assert_allclose(
                denominators["Sum"] / denominators["Parents"],
                group["MeanDisagreement"][method],
                rtol=1e-14,
            )
        statuses = group["Diagnostic"]["NodesByConsistencyStatus"]
        undefined = group["Diagnostic"]["NodesByResidualMax"][-1]
        self.assertEqual(
            sum(
                entry["Nodes"]
                for name, entry in statuses.items()
                if name != "ok"
            ),
            undefined["Nodes"],
        )
        # Every diagnostic table closes to the group's totals
        for name, group in summary["Quadratures"]["4x8"]["Groups"].items():
            for variant_group in (group, group[INCLUSIVE]):
                tables = variant_group["Diagnostic"]
                totals = tables["Totals"]
                self.assertEqual(totals["Parents"], group["Parents"], name)
                self.assertEqual(totals["Nodes"], 32 * group["Parents"])
                self.assertLessEqual(
                    totals["ClosureError"], ROUNDOFF * max(1, group["Parents"])
                )
                node_tables = [
                    tables[key]
                    for key in (
                        "NodesByResidualMax",
                        "NodesByResidualMedian",
                        "NodesByExtent",
                        "NodesByAnchorDistance",
                    )
                ]
                node_tables.append(
                    list(tables["NodesByConsistencyStatus"].values())
                )
                for table in node_tables:
                    self.assertEqual(
                        sum(entry["Nodes"] for entry in table), totals["Nodes"]
                    )
                    self.assertAlmostEqual(
                        math.fsum(
                            entry["WeightFractionSum"] for entry in table
                        ),
                        totals["WeightFractionSum"],
                        delta=ROUNDOFF,
                    )
                # A residual belongs to an owner: each owner in one bin
                for key in ("NodesByResidualMax", "NodesByResidualMedian"):
                    self.assertEqual(
                        sum(entry["Owners"] for entry in tables[key]),
                        totals["Owners"],
                    )
                for key, table in tables.items():
                    if key.startswith("Parents"):
                        self.assertEqual(
                            sum(entry["Parents"] for entry in table),
                            group["Parents"],
                            key,
                        )
        # Conservative: flagged crossings are uncertain, not visible
        row = studies_flagged[0].parent_rows[-1]
        self.assertGreater(row[PRODUCTION]["UncertainVisibilityWeight"], 0.0)
        self.assertEqual(
            row[INCLUSIVE][PRODUCTION]["UncertainVisibilityWeight"], 0.0
        )
        self.assertNotIn(CONSERVATIVE, row)
        # Outputs refuse to overwrite
        prefix = self.path("Study")
        paths = write_study(prefix, summary, studies, write_nodes=True)
        hashes = file_hashes(paths)
        with self.assertRaisesRegex(ValueError, "already exists"):
            write_study(prefix, summary, studies, write_nodes=True)
        self.assertEqual(file_hashes(paths), hashes)
        with h5py.File(prefix + "_nodes.h5", "r") as h5file:
            group = h5file["Quadrature4x8"]
            self.assertEqual(
                len(group["Nearest/OwnerRayIndex"]),
                len(request.parents) * 32,
            )
            self.assertIn("ConsistencyPairs/EpsilonPair", group)
        with open(prefix + "_summary.json") as open_file:
            self.assertEqual(json.load(open_file)["Integrations"], 0)

    def test_missing_and_foreign_references(self):
        beam_set, _, request = self.request_and_rays(rounds=0)
        self.rays(request, self.path("Rays"))
        foreign = read_reference_files(
            [self.path("Rays")], "0" * 64, strict=False
        )
        self.assertGreater(foreign.num_other_fingerprint, 0)
        with no_tracing():
            with self.assertRaisesRegex(ValueError, "no reference result"):
                compare_neighbors(
                    request, beam_set, foreign, {"white": white_sky}
                )

    def test_frame_geometry(self):
        beam_set, _, _ = self.request_and_rays()
        image = render_beams(
            beam_set.arrays, beam_set.metadata, white_sky, 4, 8
        )
        with no_tracing():
            summary = frame_geometry_summary(image, frame_index(image))
        g = study_geometry(image, frame_index(image), np.arange(117))
        good = g.target_mask == 0
        w = g.weights / sum(g.weights)
        a, b = g.production, g.nearest
        fraction = (a.owner_row[good] != b.owner_row[good]) @ w
        self.assertAlmostEqual(
            summary["OwnerChange"]["WeightFraction"]["Mean"],
            sum(fraction) / len(fraction),
        )
        sky = a.node_class[good] == ESCAPED_CLASS
        self.assertEqual(
            summary["Extent"][PRODUCTION]["ParentsAnyAbove2Pi"],
            sum(any(row) for row in sky & (a.extent[good] > 2 * np.pi)),
        )
        delta = abs(sky @ w - (b.node_class[good] == ESCAPED_CLASS) @ w)
        self.assertAlmostEqual(
            summary["PredictedCoverageChange"]["Max"], max(delta)
        )
        self.assertEqual(summary["Parents"], 13 * 9)
        self.assertEqual(
            summary["Checks"]["DistanceInvariant"]["Violations"], 0
        )
        self.assertGreater(summary["OwnerChange"]["ParentsWithChange"], 0)
        self.assertEqual(
            sum(summary["Consistency"]["OwnerStatus"].values()),
            summary["Consistency"]["Owners"],
        )
        # The residual bins close: every unmasked node once, each owner in
        # one bin, and the normalized weights add up to the parent count
        totals = summary["Consistency"]["UnmaskedNodeTotals"]
        bins = summary["Consistency"]["UnmaskedNodeWeightByResidualMax"]
        unmasked = summary["Parents"] - summary["MaskedParents"]
        self.assertEqual(totals["Parents"], unmasked)
        self.assertEqual(totals["Nodes"], 32 * unmasked)
        self.assertEqual(sum(entry["Nodes"] for entry in bins), 32 * unmasked)
        self.assertEqual(
            sum(entry["Owners"] for entry in bins), totals["Owners"]
        )
        self.assertLessEqual(totals["ClosureError"], ROUNDOFF * unmasked)
        self.assertAlmostEqual(
            math.fsum(entry["WeightFractionSum"] for entry in bins),
            unmasked,
            delta=ROUNDOFF * unmasked,
        )
        # The captured disk has owners without a residual
        self.assertGreater(bins[-1]["Nodes"], 0)
        self.assertIsNone(bins[-1]["Low"])

    def test_cli_offline(self):
        _, files = trace_and_refine(
            FakeBeamTracer(), 1, beam_file_prefix=self.path("Beam_beams")
        )
        runner = CliRunner()
        beam_args = sum((["--replay-beams", f] for f in files), [])
        request_file = self.path("Request.h5")
        result = runner.invoke(
            validate_beams_command,
            ["plan"]
            + beam_args
            + ["--pixel", "3", "4", "--control", "mixed"]
            + ["--quadrature", "4", "8", "--request-file", request_file],
            catch_exceptions=False,
        )
        self.assertEqual(result.exit_code, 0, result.output)
        request = read_request(request_file)
        self.rays(request, self.path("Rays"))
        inputs = (
            files
            + [request_file]
            + sorted(
                os.path.join(self.test_dir, name)
                for name in os.listdir(self.test_dir)
                if name.startswith("Rays")
            )
        )
        before = file_hashes(inputs)
        arguments = (
            [request_file]
            + beam_args
            + ["--reference", self.path("Rays"), "--sky", "white"]
            + ["--sky", "checker", "--quadrature", "4", "8"]
            + ["--neighbors", "3", "--frame-geometry", "4", "8"]
            + ["-o", self.path("Neighbors"), "--write-nodes"]
        )
        with no_tracing():
            result = runner.invoke(
                compare_beam_neighbors_command,
                arguments,
                catch_exceptions=False,
            )
        self.assertEqual(result.exit_code, 0, result.output)
        outputs = [
            self.path("Neighbors" + suffix)
            for suffix in (
                "_summary.json",
                "_parents.json",
                "_table.txt",
                "_nodes.h5",
            )
        ]
        for path in outputs:
            self.assertTrue(os.path.isfile(path), path)
        with open(outputs[0]) as open_file:
            summary = json.load(open_file)
        self.assertEqual(summary["Settings"]["Skies"], ["white", "checker"])
        self.assertEqual(summary["Settings"]["NumNeighbors"], 3)
        self.assertIsNotNone(summary["FrameGeometry"])
        self.assertTrue(summary["SameBeamsAsPlan"])
        # Existing outputs are never overwritten
        hashes = file_hashes(outputs)
        with no_tracing():
            result = runner.invoke(compare_beam_neighbors_command, arguments)
        self.assertNotEqual(result.exit_code, 0)
        self.assertEqual(file_hashes(outputs), hashes)
        # A quadrature that the request doesn't have
        with no_tracing():
            result = runner.invoke(
                compare_beam_neighbors_command,
                [request_file]
                + beam_args
                + ["--reference", self.path("Rays")]
                + ["--quadrature", "8", "16", "-o", self.path("Other")],
            )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("no quadratures", result.output)
        self.assertEqual(file_hashes(inputs), before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
