# Distributed under the MIT License.
# See LICENSE.txt for details.

import dataclasses
import hashlib
import json
import logging
import os
import shutil
import struct
import unittest
from unittest import mock

import h5py
import numpy as np
import numpy.testing as npt
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
import spectre.Visualization.BeamRefinement as ref
from spectre.Informer import unit_test_build_path
from spectre.RayTracer.ReadBeams import ARRAYS, LEGEND, cache_key, fingerprint
from spectre.Visualization.BeamRefinement import (
    AnalyticBeamTracer,
    BeamSet,
    batch_paths,
    check_live_identity,
    execute_plan,
    identity_digest,
    identity_table,
    load_beams,
    partition_ranks,
    plan_refinement,
    read_manifest,
    read_plan,
    resume_refinement,
    trace_and_refine,
    write_plan,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    TIME_LIMIT_REACHED,
    flat_space_beams,
    merge_beams,
    render_beams,
    subdivision_requests,
)
from spectre.Visualization.RenderBlackHole import render_black_hole_command

TARGET_RADIUS = 100.0
RESOLUTION = (13, 9)
# A captured disk around the center of pixel (6, 4) in continuous pixel
# coordinates (right, down) with radius 0.4. Its central sample and the four
# axis subsamples at 1/3 pixels are captured, everything else escapes. Round 1
# selects the 13 pixels within 2 pixels of (6, 4); round 2 selects the 8
# pixels at (+-2, +-1) and (+-1, +-2), which reach the captured axis
# subsamples; round 3 selects none.
BLOB = (6.5, 4.5, 0.4)


def pixel(column, row, nx=RESOLUTION[0]):
    return row * nx + column


ROUND1_PARENTS = sorted(
    pixel(6 + dx, 4 + dy)
    for dx in range(-2, 3)
    for dy in range(-2, 3)
    if dx**2 + dy**2 <= 4
)
ROUND2_PARENTS = sorted(
    pixel(6 + dx, 4 + dy)
    for dx, dy in [(2, 1), (2, -1), (-2, 1), (-2, -1)] + [
        (1, 2),
        (1, -2),
        (-1, 2),
        (-1, -2),
    ]
)


def complete_rows(arrays, geometry):
    """All columns of the beam table for synthetic flat-space samples.

    'geometry' holds the same samples, all escaped, for the launch directions
    and axes. Escaped rows cross the target sphere at R n with Pi = -n.
    """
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
    """Write a beam table like `trace_beams` (all columns as doubles)."""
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


class FakeTracer:
    """Counting stand-in for `AnalyticBeamTracer` with flat-space geometry
    and a captured disk. It partitions like `trace_beams` and writes the same
    tables."""

    def __init__(
        self,
        resolution=RESOLUTION,
        projection="perspective",
        extent=(40.0, 30.0),
        blob=BLOB,
        parent_status=None,
        overrides=None,
    ):
        self.resolution = resolution
        self.projection = projection
        self.extent = extent
        self.blob = blob
        # Parent -> (RayStatus, BeamValid) for all of its samples
        self.parent_status = parent_status or {}
        self.overrides = overrides or {}
        self.launches = {}
        self.num_trace_calls = 0
        self.num_traced_samples = 0
        self.num_probes = 0

    def _metadata(self, batch, rank, num_ranks, num_samples):
        _, metadata = flat_space_beams(
            self.resolution,
            projection=self.projection,
            extent=self.extent,
            ray_index=[0],
        )
        metadata.update(
            TargetRadius=TARGET_RADIUS,
            EscapeRadius=np.nan,
            Epoch=0.0,
            AbsTol=1e-6,
            Batch=float(batch),
            Rank=float(rank),
            NumRanks=float(num_ranks),
            NumSamples=float(num_samples),
        )
        metadata.update(self.overrides)
        metadata["CacheKey"] = cache_key(metadata)
        return metadata

    def metadata(self):
        self.num_probes += 1
        return self._metadata(0, 0, 1, 0)

    def status(self, ray_index, offsets):
        nx = self.resolution[0]
        x = ray_index % nx + 0.5 + offsets[:, 0]
        y = ray_index // nx + 0.5 + offsets[:, 1]
        center_x, center_y, radius = self.blob
        captured = (x - center_x) ** 2 + (y - center_y) ** 2 < radius**2
        status = np.where(captured, CAPTURED, ESCAPED)
        beam_valid = ~captured
        for parent, (parent_status, valid) in self.parent_status.items():
            selected = ray_index == parent
            status[selected] = parent_status
            beam_valid[selected] = valid
        return status, beam_valid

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
        num_rays = self.resolution[0] * self.resolution[1]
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
        self.launches.setdefault(batch, []).extend(
            zip(
                ray.tolist(),
                ids.tolist(),
                offsets[:, 0].tolist(),
                offsets[:, 1].tolist(),
            )
        )
        self.num_traced_samples += len(ray)
        status, beam_valid = self.status(ray, offsets)
        samples = dict(
            ray_index=ray,
            pixel_offset=offsets,
            sample_id=ids,
            projection=self.projection,
            extent=self.extent,
        )
        arrays, _ = flat_space_beams(
            self.resolution, ray_status=status, beam_valid=beam_valid, **samples
        )
        geometry, _ = flat_space_beams(self.resolution, **samples)
        arrays = complete_rows(arrays, geometry)
        metadata = self._metadata(batch, rank, num_ranks, num_samples)
        if output_file_name is not None:
            write_table(output_file_name, arrays, metadata)
        return arrays, metadata


def never_called():
    raise AssertionError("The tracer must not be constructed.")


def file_hashes(paths):
    result = {}
    for path in paths:
        with open(path, "rb") as open_file:
            result[path] = hashlib.sha256(open_file.read()).hexdigest()
    return result


def launch_set(plan):
    return set(map(tuple, plan.requests.tolist()))


class TestBeamRefinement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Kokkos runs on a fixed number of threads per process
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamRefinement"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def fresh(self, name, rounds, tracer=None):
        """Fresh run with 'rounds' refinement rounds, as '--beams' does."""
        tracer = tracer or FakeTracer()
        beam_set, files = trace_and_refine(
            tracer, rounds, beam_file_prefix=self.path(name + "_beams")
        )
        return tracer, beam_set, files

    def assert_same_frames(self, lhs, rhs):
        """Exact equality of two merged frames: keys, offsets, statuses, flags
        and geometry, with NaN in the same places."""
        self.assertEqual(set(lhs.arrays), set(rhs.arrays))
        for name in lhs.arrays:
            npt.assert_array_equal(
                lhs.arrays[name], rhs.arrays[name], err_msg=name
            )

    def assert_same_images(self, lhs, rhs):
        """The images of identical rows in identical order agree to roundoff
        (rtol 1e-14), with NaN where masked in both."""

        def sky(x):
            return np.stack([1.0 + x[:, 2], 2.0 + x[:, 0], np.ones(len(x))], -1)

        images = [render_beams(s.arrays, s.metadata, sky) for s in (lhs, rhs)]
        npt.assert_array_equal(
            np.isnan(images[0].linear), np.isnan(images[1].linear)
        )
        npt.assert_allclose(
            images[0].linear, images[1].linear, rtol=1e-14, atol=0.0
        )
        for name, mask in images[0].masks.items():
            npt.assert_array_equal(mask, images[1].masks[name], err_msg=name)
        npt.assert_array_equal(
            images[0].subdivision_requests, images[1].subdivision_requests
        )

    def test_identities_and_paths(self):
        self.assertEqual(ref._decode(np.array(b"scene")), "scene")
        self.assertEqual(ref.partition_ranks(5, 2, 3), (3, 2))
        self.assertEqual(ref.partition_ranks(1, 0, 2), (0, 0))
        self.assertEqual(
            ref.diff_cache_keys("A=x=y\nB=1\n", "A=x\n"),
            [
                "A: expected 'x=y', actual 'x'",
                "B: expected '1', actual '<missing>'",
            ],
        )
        with self.assertLogs(level="WARNING") as entries:
            ref.warn_escape_radius(dict(TargetRadius=12, EscapeRadius=10))
        self.assertIn(
            "radius 10 is at or inside the target radius 12", entries.output[0]
        )
        counts = ref.status_counts(
            dict(
                RayStatus=[1, 2, 3, 4, 0, 1, 1], BeamValid=[1, 0, 0, 0, 0, 0, 1]
            )
        )
        self.assertEqual(
            counts,
            {
                "valid escaped": 2,
                "captured": 1,
                "escaped without derivatives": 1,
                "outside background": 1,
                "failed": 1,
                "time limit reached": 1,
            },
        )
        _, baseline, files = self.fresh("Known", 1)
        plan = plan_refinement(baseline)
        self.assertEqual(baseline.batches, (0, 1))
        self.assertEqual(baseline.frame, 0)
        self.assertEqual(
            ref.RefinementReport(baseline).remaining_requests.shape, (0,)
        )
        self.assertEqual(plan.num_candidates, 72)
        self.assertEqual(plan.num_reused, 8)
        self.assertEqual(plan.num_requests, 64)
        self.assertEqual(plan.ray_indices.dtype, np.uint64)
        self.assertEqual(plan.sample_ids.dtype, np.uint64)
        npt.assert_array_equal(
            np.column_stack(
                (plan.ray_indices, plan.sample_ids, plan.pixel_offsets)
            ),
            plan.requests,
        )
        self.assertTrue(plan.pixel_offsets.flags.c_contiguous)
        table = np.array([[7.0, 9.0, -0.25, -0.0]])
        packed = struct.pack("<4d", 7, 9, -0.25, 0)
        self.assertEqual(
            identity_digest(table),
            hashlib.sha256(b"BeamIdentities v1 1\n" + packed).hexdigest(),
        )
        header = (
            b"BeamRequest v1\nFrame=2\nBatch=5\nSubdivisionFactor=3\n"
            b"FilterRadius=0.5\nBaselineDigest=base\nCacheKey\nA=b\n"
        )
        self.assertEqual(
            ref.request_digest(2, 5, "A=b\n", "base", table, 3, 0.5),
            hashlib.sha256(header + packed).hexdigest(),
        )
        paths = batch_paths(self.path("A"), 2, 9)
        staging = self.path("A_beams_batch2.staging")
        self.assertEqual(paths.marker, os.path.join(staging, "staging.json"))
        self.assertEqual(paths.staged(8), os.path.join(staging, "rank8.h5"))
        self.assertEqual(
            paths.partial(2), os.path.join(staging, "rank2.partial.h5")
        )
        self.assertEqual(ref._num_owned(plan, 117, 0, 9), 0)
        self.assertEqual(
            ref._staging_marker(plan, 9)["RequestDigest"], plan.request_digest
        )
        provenance = ref.read_provenance(files[0])
        self.assertEqual(
            (provenance.rank, provenance.batch, provenance.num_rows),
            (0, 0, 117),
        )
        with open(files[0], "rb") as source:
            self.assertEqual(
                ref._file_sha256(files[0]),
                hashlib.sha256(source.read()).hexdigest(),
            )
        self.assertEqual(len(ref._read_rows(files[0], 0)), 117)

    def test_rounds_of_the_fixture(self):
        tracer, beam_set, _ = self.fresh("Fresh", 3)
        self.assertEqual(sorted(tracer.launches), [0, 1, 2])
        self.assertEqual(len(tracer.launches[0]), 117)
        self.assertEqual(len(tracer.launches[1]), 8 * len(ROUND1_PARENTS))
        self.assertEqual(len(tracer.launches[2]), 8 * len(ROUND2_PARENTS))
        self.assertEqual(
            sorted({ray for ray, *_ in tracer.launches[1]}), ROUND1_PARENTS
        )
        self.assertEqual(
            sorted({ray for ray, *_ in tracer.launches[2]}), ROUND2_PARENTS
        )
        # The third round finds nothing, so it doesn't trace
        self.assertEqual(beam_set.num_rows, 117 + 8 * 13 + 8 * 8)
        self.assertEqual(
            len(subdivision_requests(beam_set.arrays, beam_set.metadata)), 0
        )

    def test_equivalence(self):
        # Fresh run with two rounds
        _, _, fresh_files = self.fresh("Fresh", 2)
        fresh = load_beams(fresh_files)
        # One round, then one resumed round
        first_tracer, _, base_files = self.fresh("Base", 1)
        baseline = load_beams(list(reversed(base_files)))
        before = file_hashes(base_files)
        plan = plan_refinement(baseline)
        self.assertEqual(plan.batch, 2)
        self.assertEqual(list(plan.eligible_parents), ROUND2_PARENTS)
        self.assertEqual(plan.num_candidates, 72)
        self.assertEqual(plan.num_reused, 8)
        self.assertEqual(plan.num_requests, 64)
        self.assertEqual(plan.num_escaped_parents, 8)
        self.assertEqual(plan.num_captured_parents, 0)
        tracer = FakeTracer()
        report = resume_refinement(
            baseline, 1, lambda: tracer, self.path("Resumed")
        )
        self.assertEqual(report.stopping_reason[:7], "reached")
        self.assertEqual(len(report.remaining_requests), 0)
        self.assertEqual(report.final.num_rows, fresh.num_rows)
        self.assert_same_frames(report.final, fresh)
        self.assert_same_images(report.final, fresh)
        # Exactly the missing samples were launched, once
        self.assertEqual(tracer.num_trace_calls, 1)
        self.assertEqual(report.num_traced_samples, 64)
        self.assertEqual(set(tracer.launches[2]), launch_set(plan))
        self.assertEqual(len(tracer.launches[2]), 64)
        # Same launches and IDs as the uninterrupted run
        fresh_tracer, _, _ = self.fresh("Fresh2", 2)
        self.assertEqual(
            sorted(tracer.launches[2]), sorted(fresh_tracer.launches[2])
        )
        self.assertEqual(file_hashes(base_files), before)
        # The original files alone still give the original frame
        self.assert_same_frames(load_beams(base_files), baseline)
        del first_tracer

    def test_no_duplicate_work(self):
        _, _, base_files = self.fresh("Base", 1)
        baseline = load_beams(base_files)
        plan = plan_refinement(baseline)
        # Zero rounds and plans issue no integrations
        report = resume_refinement(baseline, 0, never_called, self.path("Zero"))
        self.assertEqual(
            report.stopping_reason, "zero additional rounds requested"
        )
        self.assertEqual(report.num_trace_calls, 0)
        self.assertEqual(list(report.remaining_requests), ROUND2_PARENTS)
        # Execute the plan once
        tracer = FakeTracer()
        result = execute_plan(plan, baseline, lambda: tracer, self.path("New"))
        self.assertEqual(result.status, "completed")
        self.assertEqual(tracer.num_trace_calls, 1)
        self.assertEqual(tracer.num_probes, 1)
        # Replaying the completed plan is a no-op without a tracer
        again = execute_plan(plan, baseline, never_called, self.path("New"))
        self.assertEqual(again.status, "already completed")
        self.assertEqual(again.manifest, result.manifest)
        merged = load_beams(base_files, manifests=[result.manifest])
        done = execute_plan(plan, merged, never_called, self.path("Other"))
        self.assertEqual(done.status, "already completed")
        self.assertFalse(os.path.exists(self.path("Other_beams_batch2.json")))
        # The next round is genuinely new: nothing is missing
        final = plan_refinement(merged)
        self.assertEqual(final.batch, 3)
        self.assertEqual(final.num_requests, 0)
        self.assertNotEqual(final.request_digest, plan.request_digest)
        empty = execute_plan(final, merged, never_called, self.path("Empty"))
        self.assertEqual(empty.status, "empty")
        report = resume_refinement(merged, 3, never_called, self.path("Done"))
        self.assertEqual(report.stopping_reason, "no samples are missing")
        self.assertEqual(report.num_trace_calls, 0)
        self.assertFalse(
            any(
                name.startswith("Empty") or name.startswith("Done")
                for name in os.listdir(self.test_dir)
            )
        )

    def test_persistence(self):
        _, _, base_files = self.fresh("Base", 1)
        before = file_hashes(base_files)
        baseline = load_beams(base_files)
        plan = plan_refinement(baseline)
        # File order doesn't matter
        shuffled = load_beams(list(reversed(base_files)))
        self.assertEqual(
            plan_refinement(shuffled).request_digest, plan.request_digest
        )
        # A file given twice is ambiguous
        with self.assertRaisesRegex(ValueError, "more than once"):
            load_beams(base_files + base_files[:1])

        # Nine ranks: ranks 0, 1, 7 and 8 own no requested parents
        tracer = FakeTracer()
        prefix = self.path("Ranks")
        staged = execute_plan(
            plan, baseline, lambda: tracer, prefix, num_ranks=9, ranks=[3]
        )
        self.assertEqual(staged.status, "staged")
        self.assertEqual(staged.traced_ranks, (3,))
        self.assertEqual(staged.missing_ranks, (0, 1, 2, 4, 5, 6, 7, 8))
        paths = batch_paths(prefix, plan.batch, 9)
        # Leftover output of an interrupted trace is never merged
        with open(paths.partial(4), "wb") as open_file:
            open_file.write(b"interrupted")
        # A different partition can't reuse the staging directory
        with self.assertRaisesRegex(ValueError, "another request or partition"):
            execute_plan(plan, baseline, never_called, prefix, num_ranks=3)
        result = execute_plan(
            plan, baseline, lambda: tracer, prefix, num_ranks=9
        )
        self.assertEqual(result.status, "completed")
        self.assertEqual(result.reused_ranks, (3,))
        self.assertEqual(sorted(result.traced_ranks), [0, 1, 2, 4, 5, 6, 7, 8])
        self.assertFalse(os.path.exists(paths.staging))
        # Every logical sample was traced once across the calls
        self.assertEqual(
            sorted(tracer.launches[plan.batch]), sorted(launch_set(plan))
        )
        with open(result.manifest) as open_file:
            manifest = json.load(open_file)
        self.assertEqual(manifest["NumRanks"], 9)
        self.assertEqual(
            sum(entry["NumRows"] for entry in manifest["Files"]), 64
        )
        self.assertEqual(manifest["Files"][0]["NumRows"], 0)
        self.assertEqual(manifest["Files"][8]["NumRows"], 0)
        self.assertEqual(manifest["RequestDigest"], plan.request_digest)
        # The manifest has the same permissions as the rank files it lists,
        # not the owner-only mode of a temporary file
        rank_file = os.path.join(
            os.path.dirname(result.manifest), manifest["Files"][0]["Path"]
        )
        self.assertEqual(
            os.stat(result.manifest).st_mode, os.stat(rank_file).st_mode
        )
        # Same union as a single rank
        nine = load_beams(base_files, manifests=[result.manifest])
        _, _, fresh_files = self.fresh("Fresh", 2)
        self.assert_same_frames(nine, load_beams(fresh_files))
        self.assertEqual(len(nine.provenance), 11)
        self.assertEqual(sorted({p.num_ranks for p in nine.provenance}), [1, 9])

        # Missing ranks are rejected
        with self.assertRaisesRegex(ValueError, "Missing"):
            load_beams(base_files + list(result.files[:-1]))
        # A second execution of the same batch is a duplicate
        other = execute_plan(
            plan,
            baseline,
            lambda: FakeTracer(),
            self.path("Twice"),
            num_ranks=9,
        )
        self.assertEqual(other.status, "completed")
        with self.assertRaisesRegex(ValueError, "Ranks repeat"):
            load_beams(base_files + list(result.files) + [other.files[3]])
        # Files modified after publishing are rejected
        with open(result.files[0], "ab") as open_file:
            open_file.write(b"\0")
        with self.assertRaisesRegex(ValueError, "changed after"):
            read_manifest(result.manifest)

        # Corrupt staged output gets recovery instructions
        corrupt_prefix = self.path("Corrupt")
        corrupt = batch_paths(corrupt_prefix, plan.batch, 1)
        os.makedirs(corrupt.staging)
        with open(corrupt.staged(0), "wb") as open_file:
            open_file.write(b"not an H5 file")
        with self.assertRaisesRegex(ValueError, "delete it"):
            execute_plan(plan, baseline, never_called, corrupt_prefix)
        # Output collisions
        collision = batch_paths(self.path("Collision"), plan.batch, 1)
        with open(collision.ranks[0], "w") as open_file:
            open_file.write("existing")
        with self.assertRaisesRegex(ValueError, "fresh output prefix"):
            execute_plan(plan, baseline, never_called, self.path("Collision"))
        foreign = batch_paths(self.path("Foreign"), plan.batch, 1)
        with open(foreign.manifest, "w") as open_file:
            json.dump({"RequestDigest": "0" * 64}, open_file)
        with self.assertRaisesRegex(ValueError, "different request"):
            execute_plan(plan, baseline, never_called, self.path("Foreign"))

        # Stale plans, conflicting offsets and modified request files
        with self.assertRaisesRegex(ValueError, "stale"):
            execute_plan(
                plan, load_beams(base_files[:1]), never_called, self.path("S")
            )
        conflicting = plan.requests.copy()
        # A saved key with other offsets than the saved ones
        conflicting[0] = [ROUND1_PARENTS[0], 1, 0.25, 0.25]
        conflicting = conflicting[
            np.lexsort((conflicting[:, 1], conflicting[:, 0]))
        ]
        with self.assertRaisesRegex(ValueError, "offsets"):
            execute_plan(
                dataclasses.replace(plan, requests=conflicting),
                baseline,
                never_called,
                self.path("C"),
            )
        request_file = self.path("Plan.h5")
        write_plan(plan, request_file)
        with self.assertRaisesRegex(ValueError, "already exists"):
            write_plan(plan, request_file)
        with h5py.File(request_file, "r+") as h5file:
            h5file["BeamRequest/Requests"][0, 2] += 1e-15
        with self.assertRaisesRegex(ValueError, "modified"):
            read_plan(request_file)
        self.assertEqual(file_hashes(base_files), before)

    def test_interruptions(self):
        """Recovery from an interruption at each stage of an execution with
        three ranks (16, 32 and 16 of the 64 requests)."""
        _, _, base_files = self.fresh("Base", 1)
        before = file_hashes(base_files)
        baseline = load_beams(base_files)
        plan = plan_refinement(baseline)
        _, fresh_files = self.fresh("Fresh", 2)[1:]
        expected = load_beams(fresh_files)

        def stage_all(prefix):
            tracer = FakeTracer()
            for rank in range(3):
                result = execute_plan(
                    plan, baseline, lambda: tracer, prefix, 3, ranks=[rank]
                )
                # Rank jobs only stage, even the last one
                self.assertEqual(result.status, "staged")
                self.assertIsNone(result.manifest)
            self.assertEqual(result.missing_ranks, ())
            self.assertEqual(tracer.num_traced_samples, 64)
            return batch_paths(prefix, plan.batch, 3)

        def finish(prefix, paths):
            result = execute_plan(plan, baseline, never_called, prefix, 3)
            self.assertEqual(result.status, "completed")
            self.assertEqual(result.traced_ranks, ())
            self.assertFalse(os.path.exists(paths.staging))
            merged = load_beams(base_files, manifests=[result.manifest])
            self.assert_same_frames(merged, expected)

        # During the integration of a rank: a stale marker write and a
        # partial file are discarded, and only that rank is traced again
        prefix = self.path("DuringTrace")
        paths = batch_paths(prefix, plan.batch, 3)
        os.makedirs(paths.staging)
        with open(paths.marker + ".interrupted.tmp", "w") as open_file:
            open_file.write("{")
        stage_all(prefix)
        os.remove(paths.staged(1))
        with open(paths.partial(1), "wb") as open_file:
            open_file.write(b"interrupted")
        tracer = FakeTracer()
        result = execute_plan(plan, baseline, lambda: tracer, prefix, 3)
        self.assertEqual(result.status, "completed")
        self.assertEqual(result.traced_ranks, (1,))
        self.assertEqual(tracer.num_traced_samples, 32)
        self.assertFalse(os.path.exists(paths.partial(1)))

        # After some or all ranks are staged, during the moves to the final
        # names, and after all moves but before the manifest
        for name, num_moved in [
            ("Staged", 0),
            ("DuringPublication", 2),
            ("BeforeManifest", 3),
        ]:
            prefix = self.path(name)
            paths = stage_all(prefix)
            for rank in range(num_moved):
                os.replace(paths.staged(rank), paths.ranks[rank])
            with open(paths.manifest + ".interrupted.tmp", "w") as open_file:
                open_file.write("{")
            finish(prefix, paths)

        # A moved file that was replaced afterwards is never merged
        prefix = self.path("Modified")
        paths = stage_all(prefix)
        os.replace(paths.staged(0), paths.ranks[0])
        shutil.copyfile(paths.staged(2), paths.ranks[0])
        with self.assertRaisesRegex(ValueError, "delete it"):
            execute_plan(plan, baseline, never_called, prefix, 3)
        self.assertFalse(os.path.exists(paths.manifest))
        self.assertEqual(file_hashes(base_files), before)

    def test_identity(self):
        _, _, base_files = self.fresh("Base", 1)
        baseline = load_beams(base_files)
        plan = plan_refinement(baseline)
        for overrides, entry in [
            (
                {
                    "Background": (
                        "KerrSchild(Mass=1,Spin=[0,0,0.6],Center=[0,0,0])"
                    )
                },
                "Background",
            ),
            ({"CameraPositionX": 51.0}, "CameraPositionX"),
            ({"Frame": 1.0}, "Frame"),
            ({"TargetRadius": 120.0}, "TargetRadius"),
            ({"AbsTol": 1e-8}, "AbsTol"),
            ({"ProjectionParameter0": 41.0}, "ProjectionParameter0"),
        ]:
            tracer = FakeTracer(overrides=overrides)
            with self.assertRaisesRegex(ValueError, entry):
                execute_plan(plan, baseline, lambda: tracer, self.path(entry))
            self.assertEqual(tracer.num_trace_calls, 0, entry)
            self.assertEqual(tracer.num_probes, 1, entry)
        # A label cannot establish immutable data, even with an unchanged path.
        numeric = {
            "Background": "NumericData(BBH,v3)",
            "BackgroundType": "NumericData",
        }
        _, _, numeric_files = self.fresh(
            "Numeric", 0, tracer=FakeTracer(overrides=numeric)
        )
        numeric_baseline = load_beams(numeric_files)
        numeric_plan = plan_refinement(numeric_baseline)
        tracer = FakeTracer(
            overrides=dict(numeric, Background="NumericData(BBH,v4)")
        )
        self.assertIsNone(numeric_plan.fingerprint)
        self.assertFalse(os.path.exists(self.path("N")))
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            execute_plan(
                numeric_plan, numeric_baseline, lambda: tracer, self.path("N")
            )
        self.assertEqual(tracer.num_trace_calls, 0)
        # Not reusable: replay works, plans don't execute
        _, _, opaque_files = self.fresh(
            "Opaque", 0, tracer=FakeTracer(overrides={"CacheReusable": 0.0})
        )
        opaque = load_beams(opaque_files)
        render_beams(opaque.arrays, opaque.metadata, lambda x: np.ones(len(x)))
        opaque_plan = plan_refinement(opaque)
        self.assertIsNone(opaque_plan.fingerprint)
        with self.assertRaisesRegex(ValueError, "reusable"):
            write_plan(opaque_plan, self.path("Opaque.h5"))
        with self.assertRaises(ValueError):
            execute_plan(opaque_plan, opaque, never_called, self.path("O"))
        with self.assertRaisesRegex(ValueError, "identified"):
            check_live_identity(
                plan.cache_key,
                FakeTracer(overrides={"CacheReusable": 0.0}).metadata(),
            )
        # Display options don't change the physical identity
        display = dict(baseline.metadata, SkyTexture="checker", SkyExposure=2.0)
        self.assertEqual(fingerprint(display), plan.fingerprint)
        check_live_identity(plan.cache_key, display)

    def test_visibility(self):
        center = pixel(6, 4)
        failed = pixel(8, 4)
        time_limited = pixel(6, 6)
        unavailable = pixel(4, 4)
        tracer = FakeTracer(
            parent_status={
                failed: (FAILED, False),
                time_limited: (TIME_LIMIT_REACHED, False),
                unavailable: (ESCAPED, False),
            }
        )
        beam_set = BeamSet(*tracer.trace(0))
        plan = plan_refinement(beam_set)
        expected = [
            p
            for p in ROUND1_PARENTS
            if p not in (failed, time_limited, unavailable)
        ]
        self.assertEqual(list(plan.eligible_parents), expected)
        # Captured and escaped centers both need refinement
        self.assertEqual(plan.num_captured_parents, 1)
        self.assertEqual(plan.num_escaped_parents, len(expected) - 1)
        self.assertIn(center, plan.eligible_parents)
        # The rule is the image's 'needs_subdivision' mask
        image = render_beams(
            beam_set.arrays, beam_set.metadata, lambda x: np.ones(len(x))
        )
        npt.assert_array_equal(
            image.subdivision_requests, plan.eligible_parents
        )
        npt.assert_array_equal(
            np.nonzero(image.masks["needs_subdivision"].reshape(-1))[0],
            plan.eligible_parents,
        )
        self.assertTrue(image.masks["failed"][4, 8])
        self.assertTrue(image.masks["time_limit_reached"][6, 6])
        self.assertTrue(image.masks["unavailable"][4, 4])
        # Invalid rows keep their status and are never requested again
        merged = BeamSet(
            *merge_beams(
                (beam_set.arrays, beam_set.metadata),
                tracer.trace(
                    1,
                    ray_indices=plan.ray_indices,
                    pixel_offsets=plan.pixel_offsets,
                    sample_ids=plan.sample_ids,
                ),
            )
        )
        next_plan = plan_refinement(merged)
        for parent in (failed, time_limited, unavailable):
            self.assertNotIn(parent, next_plan.eligible_parents)
            self.assertNotIn(parent, next_plan.requests[:, 0])
            self.assertEqual(np.sum(merged.arrays["RayIndex"] == parent), 1)
        # Already refined parents aren't subdivided again
        self.assertFalse(np.any(np.isin(next_plan.requests[:, 0], expected)))
        # A partial pattern is rejected
        partial = {
            name: values[merged.arrays["SampleId"] != 8]
            for name, values in merged.arrays.items()
        }
        with self.assertRaisesRegex(ValueError, "incomplete"):
            plan_refinement(BeamSet(partial, merged.metadata))

    def test_panorama_seam(self):
        for angle in (337.5, 359.0, 359.999, np.nextafter(360.0, 0.0), 360.0):
            extent = (angle, 90.0)
            wraps = angle == 360.0
            tracer = FakeTracer(
                resolution=(16, 8),
                projection="spherical",
                extent=extent,
                blob=(0.5, 4.5, 0.4),
            )
            _, _, files = self.fresh(str(angle), 0, tracer)
            plan = plan_refinement(load_beams(files))
            request = self.path(f"Plan{angle}.h5")
            write_plan(plan, request)
            self.assertEqual(
                read_plan(request).request_digest, plan.request_digest
            )
            if not wraps:
                with h5py.File(request, "r+") as file:
                    group = file[ref.REQUEST_GROUP]
                    group.attrs["Rule"] = "legacy"
                with self.assertRaisesRegex(ValueError, "panorama"):
                    read_plan(request)
            columns = sorted({int(p) % 16 for p in plan.eligible_parents})
            if wraps:
                self.assertEqual(columns, [0, 1, 2, 14, 15])
                self.assertEqual(len(plan.eligible_parents), 13)
            else:
                self.assertEqual(columns, [0, 1, 2])
                self.assertEqual(len(plan.eligible_parents), 9)

    def test_request_round_trip(self):
        _, _, base_files = self.fresh("Base", 1)
        plan = plan_refinement(load_beams(base_files))
        request_file = self.path("Plan.h5")
        write_plan(plan, request_file)
        read = read_plan(request_file)
        self.assertEqual(read.request_digest, plan.request_digest)
        self.assertEqual(read.baseline_digest, identity_digest(plan.baseline))
        # Offsets keep their float64 bits
        self.assertEqual(read.requests.tobytes(), plan.requests.tobytes())
        self.assertEqual(read.baseline.tobytes(), plan.baseline.tobytes())
        for name in ("frame", "batch", "cache_key", "fingerprint", "factor"):
            self.assertEqual(getattr(read, name), getattr(plan, name), name)
        npt.assert_array_equal(read.eligible_parents, plan.eligible_parents)
        self.assertEqual(read.baseline_batches, (0, 1))
        # The C++ reader agrees, and C++-written files pass the Python checks
        request = ray_tracer.read_beam_request(request_file)
        self.assertEqual(request["CacheKey"], plan.cache_key)
        self.assertEqual(request["RequestDigest"], plan.request_digest)
        self.assertEqual(request["Batch"], plan.batch)
        self.assertEqual(request["Requests"].tobytes(), plan.requests.tobytes())
        self.assertEqual(request["Baseline"].tobytes(), plan.baseline.tobytes())
        copy_file = self.path("Copy.h5")
        for name, column, value in [
            ("Baseline", 0, 0.25),
            ("Requests", 0, 0.25),
            ("Requests", 1, -1),
            ("Requests", 0, np.nan),
            ("Requests", 1, 2**53),
        ]:
            altered = request[name].copy()
            altered[0, column] = value
            bad = self.path("invalid" + name + ".h5")
            with self.subTest(name=name, value=value):
                error = RuntimeError if name == "Baseline" else ValueError
                with self.assertRaisesRegex(error, "identit"):
                    ray_tracer.write_beam_request(
                        bad, {**request, name: altered}
                    )
                self.assertFalse(os.path.exists(bad))
        with self.assertRaisesRegex(ValueError, "shape"):
            ray_tracer.write_beam_request(
                copy_file, dict(request, Requests=np.zeros((1, 3)))
            )
        self.assertFalse(os.path.exists(copy_file))
        ray_tracer.write_beam_request(copy_file, request)
        copy = read_plan(copy_file)
        self.assertEqual(copy.request_digest, plan.request_digest)
        self.assertEqual(copy.requests.tobytes(), plan.requests.tobytes())

        # Damage copies independently. A rejected table must leave the
        # original request readable in the same process.
        for name, pattern in [("Batch", "index below"), ("Requests", "rank")]:
            broken = self.path(name + ".h5")
            ray_tracer.write_beam_request(broken, request)
            with h5py.File(broken, "r+") as h5:
                group = h5["BeamRequest"]
                if name == "Batch":
                    group.attrs.modify(name, 0.5)
                else:
                    del group[name]
                    group.create_dataset(name, data=np.zeros(4))
            with self.assertRaisesRegex(RuntimeError, pattern):
                ray_tracer.read_beam_request(broken)
        self.assertEqual(
            ray_tracer.read_beam_request(request_file)["Batch"], plan.batch
        )

    def test_offline(self):
        _, _, base_files = self.fresh("Base", 1)
        runner = CliRunner()
        original_hashes = file_hashes(base_files)
        replay_args = []
        for name in base_files:
            replay_args += ["--replay-beams", name]
        request_file = self.path("Plan.h5")

        def forbidden(*args, **kwargs):
            raise AssertionError("Offline modes must not touch the spacetime.")

        with (
            mock.patch.object(ray_tracer, "trace_beams", side_effect=forbidden),
            mock.patch.object(ray_tracer, "KerrSchild", side_effect=forbidden),
            mock.patch.object(ray_tracer, "initialize", side_effect=forbidden),
        ):
            with self.assertLogs(level=logging.INFO) as logs:
                result = runner.invoke(
                    render_black_hole_command,
                    replay_args
                    + ["--plan-refinement", "--request-file", request_file],
                    catch_exceptions=False,
                )
            self.assertEqual(result.exit_code, 0, msg=result.output)
            text = "\n".join(logs.output)
            self.assertIn("Eligible parents: 8 (8 escaped and 0 captured", text)
            self.assertIn("72 locations, 8 reused", text)
            self.assertIn("64 missing launches", text)
            self.assertTrue(os.path.exists(request_file))
            # Replay at two quadratures, and the original files alone
            for quadrature in (["8", "16"], ["16", "32"]):
                prefix = self.path("Replay" + quadrature[0])
                result = runner.invoke(
                    render_black_hole_command,
                    replay_args + ["--quadrature", *quadrature, "-o", prefix],
                    catch_exceptions=False,
                )
                self.assertEqual(result.exit_code, 0, msg=result.output)
                replay = np.load(prefix + "_linear.npz")
                npt.assert_array_equal(
                    replay["subdivision_requests"], ROUND2_PARENTS
                )
            # Plan-only rejects rendering options; resume needs files
            result = runner.invoke(
                render_black_hole_command,
                replay_args + ["--plan-refinement", "--exposure", "2"],
            )
            self.assertNotEqual(result.exit_code, 0)
            result = runner.invoke(
                render_black_hole_command, ["--resume-refinement"]
            )
            self.assertNotEqual(result.exit_code, 0)
            self.assertIn("--replay-beams", result.output)
            result = runner.invoke(
                render_black_hole_command,
                replay_args + ["--plan-refinement", "--resume-refinement"],
            )
            self.assertNotEqual(result.exit_code, 0)
            result = runner.invoke(
                render_black_hole_command,
                replay_args + ["--beam-refinements", "2"],
            )
            self.assertNotEqual(result.exit_code, 0)
        # The live Kerr configuration doesn't match the flat-space fixture, so
        # resuming stops before tracing
        result = runner.invoke(
            render_black_hole_command,
            replay_args
            + ["--resume-refinement", "-o", self.path("Mismatch")]
            + ["--num-threads", "1"],
        )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("differs", result.output)
        self.assertEqual(file_hashes(base_files), original_hashes)
        self.assertFalse(
            any(
                name.startswith("Mismatch")
                for name in os.listdir(self.test_dir)
            )
        )

    def test_identity_validation(self):
        self.assertEqual(
            ref.partition_ranks(np.uint64(2**63), 1, 2), (2**62, 2**62)
        )
        for rank, count in ((-1, 2), (1, 1), (0, 0), (0.5, 2)):
            with self.assertRaises(ValueError):
                ref.partition_ranks(2, rank, count)
        _, baseline, _ = self.fresh("Checks", 0)
        plan = plan_refinement(baseline)
        for bad in (2**53, 2**53 + 1, -1, 0.5, np.inf, np.nan):
            with self.assertRaises(ValueError):
                write_plan(
                    dataclasses.replace(plan, batch=bad), self.path("Bad.h5")
                )
            self.assertFalse(os.path.exists(self.path("Bad.h5")))
        for field in ("Frame", "Batch"):
            changed = dict(baseline.metadata, **{field: 0.5})
            with self.assertRaises(ValueError):
                plan_refinement(BeamSet(baseline.arrays, changed))
        prefix = self.path("StaleRank")
        paths = batch_paths(prefix, plan.batch, 2)
        execute_plan(plan, baseline, FakeTracer, prefix, 2, ranks=[1])
        with h5py.File(paths.staged(1), "r+") as file:
            file["Beams/Frame0.dat"].attrs.modify("Epoch", 1.0)
        with self.assertRaisesRegex(ValueError, "stale"):
            execute_plan(plan, baseline, never_called, prefix, 2)
        self.assertFalse(os.path.exists(paths.staged(0)))
        pairs = np.array([[2.0, 5.0, -0.25, 0.0], [2.0, 7.0, 0.25, 0.0]])
        for column, value, message in [
            (2, np.nan, "non-finite"),
            (0, 2**53, "outside"),
            (1, 6.5, "non-integer"),
            (1, 4, "sorted"),
            (1, 5, "repeat the key"),
        ]:
            bad = pairs.copy()
            bad[1, column] = value
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, message):
                    ref._check_identities(bad, "requests")


class TestKerrBeamRefinement(unittest.TestCase):
    """Small real integrations in Kerr-Schild."""

    COMMON = [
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
    ]

    @classmethod
    def setUpClass(cls):
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamRefinementKerr"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def invoke(self, args, succeed=True):
        result = CliRunner().invoke(
            render_black_hole_command, args, catch_exceptions=False
        )
        if succeed:
            self.assertEqual(result.exit_code, 0, msg=result.output)
        else:
            self.assertNotEqual(result.exit_code, 0, msg=result.output)
        return result

    def assert_same_npz(self, lhs, rhs):
        lhs = np.load(lhs)
        rhs = np.load(rhs)
        self.assertEqual(set(lhs.files), set(rhs.files))
        for name in lhs.files:
            # The same rows give bitwise the same image
            npt.assert_array_equal(lhs[name], rhs[name], err_msg=name)

    def test_resume_cli(self):
        fresh = self.path("Fresh")
        self.invoke(
            ["--beams", "--beam-refinements", "1", "-o", fresh] + self.COMMON
        )
        base = self.path("Base")
        self.invoke(
            ["--beams", "--beam-refinements", "0", "-o", base] + self.COMMON
        )
        base_file = base + "_beams.h5"
        before = file_hashes([base_file])
        # Zero rounds only validate and render the baseline, without tracing
        with mock.patch.object(
            ray_tracer, "KerrSchild", side_effect=AssertionError("traced")
        ):
            self.invoke(
                ["--resume-refinement", "--resume-rounds", "0"]
                + ["--replay-beams", base_file, "-o", self.path("Zero")]
                + self.COMMON
            )
        self.assert_same_npz(self.path("Zero_linear.npz"), base + "_linear.npz")
        # One resumed round equals the fresh round
        resumed = self.path("Resumed")
        self.invoke(
            ["--resume-refinement", "--replay-beams", base_file, "-o", resumed]
            + self.COMMON
        )
        self.assert_same_npz(resumed + "_linear.npz", fresh + "_linear.npz")
        manifest = resumed + "_beams_batch1.json"
        self.assertTrue(os.path.exists(manifest))
        # Plan, execute on two ranks, and replay the union
        request_file = self.path("Plan.h5")
        self.invoke(
            ["--plan-refinement", "--replay-beams", base_file]
            + ["--request-file", request_file]
        )
        executed = self.path("Executed")
        execute_args = (
            ["--execute-request", request_file, "--replay-beams", base_file]
            + ["--beam-ranks", "2", "-o", executed]
            + self.COMMON
        )
        self.invoke(execute_args)
        replay = self.path("Replay")
        self.invoke(
            ["--replay-beams", base_file, "--beam-batch"]
            + [executed + "_beams_batch1.json", "-o", replay]
        )
        self.assert_same_npz(replay + "_linear.npz", fresh + "_linear.npz")
        # Executing the completed request again traces nothing
        with mock.patch.object(
            ray_tracer, "trace_beams", side_effect=AssertionError("traced")
        ):
            self.invoke(execute_args)
        # A different spin is rejected before tracing
        result = self.invoke(
            ["--execute-request", request_file, "--replay-beams", base_file]
            + ["-o", self.path("Spin"), "--spin", "0.3"]
            + self.COMMON,
            succeed=False,
        )
        self.assertIn("Spin", result.output)
        self.assertFalse(os.path.exists(self.path("Spin_beams_batch1.json")))
        self.assertEqual(file_hashes([base_file]), before)

    def test_cpp_consumer(self):
        background = ray_tracer.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5])
        camera = ray_tracer.Camera(
            position=[30.0, 0.0, 0.0],
            focus=[0.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=ray_tracer.PerspectiveProjection(
                opening_angle=[60.0, 46.8]
            ),
            resolution=[4, 3],
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=200.0,
        )
        tracer = AnalyticBeamTracer(background, camera, target_radius=60.0)
        beam_set, files = trace_and_refine(
            tracer, 0, beam_file_prefix=self.path("Base_beams")
        )
        baseline = load_beams(files)
        plan = plan_refinement(baseline)
        self.assertGreater(plan.num_requests, 0)
        # The live metadata of the C++ helper and of the empty trace agree
        live = ray_tracer.beam_metadata(background, camera, target_radius=60.0)
        self.assertEqual(cache_key(live), plan.cache_key)
        self.assertEqual(cache_key(tracer.metadata()), plan.cache_key)
        # A small request, executed by the C++ consumer
        small = dataclasses.replace(plan, requests=plan.requests[:8])
        request_file = self.path("Small.h5")
        write_plan(small, request_file)
        output = self.path("Cpp.h5")
        arrays, metadata = ray_tracer.execute_beam_request(
            background,
            camera,
            request_file=request_file,
            baseline_files=files,
            target_radius=60.0,
            output_file_name=output,
        )
        self.assertEqual(metadata["Batch"], small.batch)
        expected, _ = tracer.trace(
            batch=small.batch,
            ray_indices=small.ray_indices,
            pixel_offsets=small.pixel_offsets,
            sample_ids=small.sample_ids,
        )
        for name in expected:
            npt.assert_array_equal(arrays[name], expected[name], err_msg=name)
        npt.assert_array_equal(identity_table(arrays), small.requests)
        # Mismatched spin and missing baseline files stop before tracing
        other = ray_tracer.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.6])
        with self.assertRaisesRegex(Exception, "differs"):
            ray_tracer.execute_beam_request(
                other,
                camera,
                request_file=request_file,
                baseline_files=files,
                target_radius=60.0,
                output_file_name=self.path("Other.h5"),
            )
        with self.assertRaisesRegex(Exception, "No baseline files"):
            ray_tracer.execute_beam_request(
                background,
                camera,
                request_file=request_file,
                baseline_files=[],
                target_radius=60.0,
                output_file_name=self.path("Other.h5"),
            )
        self.assertFalse(os.path.exists(self.path("Other.h5")))
        del beam_set


if __name__ == "__main__":
    unittest.main(verbosity=2)
