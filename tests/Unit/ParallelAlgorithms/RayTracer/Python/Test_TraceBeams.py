# Distributed under the MIT License.
# See LICENSE.txt for details.

import os
import shutil
import tempfile
import unittest

import h5py
import numpy as np
import numpy.testing as npt

from spectre.RayTracer import (
    Camera,
    KerrSchild,
    LightBeamStatus,
    Minkowski,
    PerspectiveProjection,
    RayStatus,
    SphericalProjection,
    beam_cache_key,
    beam_metadata,
    initialize,
    trace_beams,
    trace_frame,
    trace_light_beams,
)
from spectre.RayTracer.ReadBeams import (
    ARRAYS,
    LEGEND,
    angular_jacobian,
    cache_key,
    cache_reusable,
    fingerprint,
    lookup_samples,
    oriented_source_basis,
    read_beams,
    sort_by_key,
    validate,
)

TARGET_RADIUS = 40.0
SUBFILE = "Beams/Frame0.dat"


def make_camera(
    projection=None,
    resolution=(3, 3),
    position=(20.0, 0.0, 0.0),
    center_rays=True,
):
    return Camera(
        position=list(position),
        focus=[0.0, 0.0, 0.0],
        up=[0.0, 0.0, 1.0],
        projection=projection or PerspectiveProjection(opening_angle=[30, 20]),
        resolution=list(resolution),
        center_rays=center_rays,
        start_time=0.0,
        interval=0.0,
        num_frames=1,
        integration_time=200.0,
    )


class TestTraceBeams(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    def assert_arrays_equal(self, lhs, rhs, skip=()):
        self.assertEqual(set(lhs), set(rhs))
        for name in lhs:
            if name in skip:
                continue
            # NaNs compare equal
            npt.assert_array_equal(lhs[name], rhs[name], err_msg=name)

    def trace_ranks(
        self,
        camera,
        num_ranks,
        prefix,
        background=None,
        background_id="Minkowski",
        **kwargs,
    ):
        file_names = []
        for rank in range(num_ranks):
            file_names.append(self.path(f"{prefix}{rank}.h5"))
            trace_beams(
                background or Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                rank=rank,
                num_ranks=num_ranks,
                background_id=background_id,
                output_file_name=file_names[-1],
                **kwargs,
            )
        return file_names

    def test_storage_limits(self):
        camera = make_camera(resolution=(2, 1))
        path = self.path("ids.h5")
        fresh = self.path("absent.h5")
        limit = 2**53

        def trace(ids, output):
            return trace_beams(
                Minkowski(),
                camera,
                TARGET_RADIUS,
                ray_indices=[0, 1, 1],
                sample_ids=ids,
                output_file_name=output,
            )

        trace([0, 0, limit - 1], path)
        rows, meta = read_beams(path)
        with h5py.File(path) as file:
            self.assertEqual(int(file[SUBFILE][-1, 1]), limit - 1)
        self.assertEqual(
            lookup_samples(rows, meta, [1], [limit - 1], [[0.0, 0.0]])[0], 2
        )
        with open(path, "rb") as source:
            original = source.read()
        for bad in (-1, 0.25, np.inf, np.nan, limit, limit + 1, 2**64 - 1):
            for dest in (path, fresh):
                with self.assertRaisesRegex(ValueError, "SampleId"):
                    trace([0, 0, bad], dest)
            self.assertFalse(os.path.exists(fresh))
            with open(path, "rb") as source:
                self.assertEqual(source.read(), original)
        with self.assertRaisesRegex(ValueError, "RayIndex"):
            trace_beams(Minkowski(), camera, TARGET_RADIUS, ray_indices=[0.75])
        with self.assertRaisesRegex(ValueError, "Batch"):
            trace_beams(
                Minkowski(), camera, TARGET_RADIUS, ray_indices=[], batch=limit
            )
        with self.assertRaises(OverflowError):
            beam_metadata(
                Minkowski(),
                make_camera(resolution=(2**32, 2**32)),
                TARGET_RADIUS,
            )
        with self.assertRaises(OverflowError):
            trace_frame(Minkowski(), camera, num_output_steps=2**62)
        with self.assertRaisesRegex(ValueError, "INT_MAX"):
            initialize(num_threads=2**31)
        for angle in (359.0, 359.999, np.nextafter(360.0, 0.0), 360.0):
            view = make_camera(projection=SphericalProjection([angle, 90.0]))
            data = beam_metadata(Minkowski(), view, TARGET_RADIUS)
            self.assertEqual(data["ProjectionParameter0"], angle)
        with self.assertRaises(Exception):
            SphericalProjection([np.nextafter(360.0, 361.0), 90.0])

    def test_round_trip(self):
        camera = make_camera()
        arrays, metadata = trace_beams(
            Minkowski(),
            camera,
            target_radius=TARGET_RADIUS,
            background_id="Minkowski",
            output_file_name=self.path("Beams.h5"),
        )
        for name, (_, shape, _) in ARRAYS.items():
            self.assertEqual(arrays[name].shape, (9,) + shape, name)
        npt.assert_array_equal(arrays["RayIndex"], np.arange(9))
        npt.assert_array_equal(arrays["SampleId"], 0)
        self.assertTrue(np.all(arrays["BeamValid"]))
        self.assertTrue(np.all(arrays["CentralValid"]))
        npt.assert_array_equal(arrays["RayStatus"], int(RayStatus.Escaped))
        # Flat spacetime and a static camera: the sky Jacobian is a rotation
        npt.assert_allclose(arrays["AngularDeterminant"], 1.0, atol=1e-6)
        npt.assert_allclose(
            np.linalg.det(angular_jacobian(arrays)),
            arrays["AngularDeterminant"],
            atol=1e-12,
        )
        npt.assert_allclose(
            np.linalg.norm(arrays["State"][:, :3], axis=1), TARGET_RADIUS
        )
        npt.assert_allclose(arrays["State"][:, 6], 0.0, atol=1e-10)

        with h5py.File(self.path("Beams.h5"), "r") as h5file:
            legend = [str(column) for column in h5file[SUBFILE].attrs["Legend"]]
            self.assertEqual(legend, LEGEND)
            self.assertEqual(h5file[SUBFILE].shape, (9, len(LEGEND)))

        read_arrays, read_metadata = read_beams(self.path("Beams.h5"))
        self.assert_arrays_equal(read_arrays, sort_by_key(arrays))
        expected_metadata = dict(metadata)
        del expected_metadata["Rank"]
        del expected_metadata["Batch"]
        expected_metadata["Batches"] = [0]
        self.assertEqual(set(read_metadata), set(expected_metadata))
        for key, value in expected_metadata.items():
            if isinstance(value, float) and np.isnan(value):
                self.assertTrue(np.isnan(read_metadata[key]), key)
            else:
                self.assertEqual(read_metadata[key], value, key)
        self.assertEqual(read_metadata["SchemaVersion"], 1)
        self.assertEqual(read_metadata["Epoch"], 0.0)
        self.assertEqual(read_metadata["TargetRadius"], TARGET_RADIUS)
        self.assertEqual(read_metadata["Background"], "Minkowski")
        self.assertEqual(read_metadata["BackgroundLabel"], "Minkowski")
        self.assertIn("Minkowski", read_metadata["BackgroundType"])
        self.assertEqual(read_metadata["CacheReusable"], 1.0)
        self.assertTrue(np.isnan(read_metadata["EscapeRadius"]))
        for key in ("Units", "ArrayOrder", "Orientation", "SourceBasis"):
            self.assertIn(key, read_metadata)
        # Python and C++ agree on the cache key
        self.assertEqual(cache_key(metadata), metadata["CacheKey"])
        self.assertEqual(beam_cache_key(metadata), metadata["CacheKey"])
        self.assertEqual(cache_key(read_metadata), metadata["CacheKey"])

    def test_ranks(self):
        # Two rays on three ranks: rank 0 is empty
        camera = make_camera(resolution=(2, 1))
        file_names = self.trace_ranks(camera, 3, "Ranks")
        with h5py.File(file_names[0], "r") as h5file:
            self.assertEqual(h5file[SUBFILE].shape, (0, len(LEGEND)))
            self.assertEqual(h5file[SUBFILE].attrs["Rank"], 0.0)
        (single,) = self.trace_ranks(camera, 1, "Single")
        expected, expected_metadata = read_beams(single)
        # Assemble by key regardless of the order of the files
        arrays, metadata = read_beams(file_names[::-1])
        self.assert_arrays_equal(arrays, expected)
        self.assertEqual(metadata["NumRanks"], 3)
        self.assertEqual(metadata["CacheKey"], expected_metadata["CacheKey"])
        self.assertEqual(fingerprint(metadata), fingerprint(expected_metadata))

    def test_missing_rows(self):
        camera = make_camera()
        file_names = self.trace_ranks(camera, 2, "Missing")
        with self.assertRaisesRegex(ValueError, r"Missing .* ranks \[1\]"):
            read_beams(file_names[:1])
        with self.assertRaisesRegex(ValueError, "Ranks repeat"):
            read_beams([file_names[0], file_names[0]])
        with self.assertRaisesRegex(ValueError, "no beam table"):
            read_beams(file_names, frame=1)
        # Drop a row
        truncated = self.path("Truncated.h5")
        shutil.copy(file_names[1], truncated)
        with h5py.File(truncated, "r+") as h5file:
            dataset = h5file[SUBFILE]
            dataset.resize(dataset.shape[0] - 1, axis=0)
        with self.assertRaisesRegex(ValueError, "missing rows"):
            read_beams([file_names[0], truncated])
        # Repeat a row (with a consistent sample count)
        repeated = self.path("Repeated.h5")
        shutil.copy(file_names[1], repeated)
        with h5py.File(repeated, "r+") as h5file:
            dataset = h5file[SUBFILE]
            dataset.resize(dataset.shape[0] + 1, axis=0)
            dataset[-1] = dataset[0]
            dataset.attrs["NumSamples"] = 10.0
        with h5py.File(file_names[0], "r+") as h5file:
            h5file[SUBFILE].attrs["NumSamples"] = 10.0
        with self.assertRaisesRegex(ValueError, "keys"):
            read_beams([file_names[0], repeated])
        # A different configuration can't be assembled
        other = self.trace_ranks(
            camera, 2, "Other", escape_radius=2.0 * TARGET_RADIUS
        )
        with self.assertRaisesRegex(ValueError, "different configuration"):
            read_beams([file_names[0], other[1]])

    def test_invalid_beams(self):
        # The center pixel looks into the black hole
        camera = make_camera(
            projection=PerspectiveProjection(opening_angle=[60, 60])
        )
        file_names = self.trace_ranks(
            camera,
            2,
            "Hole",
            background=KerrSchild(mass=1.0, spin=[0, 0, 0]),
            background_id="KerrSchild(M=1,a=0)",
        )
        arrays, _ = read_beams(file_names)
        captured = arrays["RayIndex"] == 4
        # Reloaded captured rays stay distinct from failed tracing and from
        # unavailable derivatives
        self.assertEqual(arrays["RayStatus"][captured], int(RayStatus.Captured))
        self.assertNotEqual(
            arrays["RayStatus"][captured], int(RayStatus.Failed)
        )
        self.assertNotEqual(
            arrays["BeamReason"][captured], int(LightBeamStatus.Unavailable)
        )
        self.assertFalse(arrays["CentralValid"][captured])
        self.assertFalse(arrays["BeamValid"][captured])
        self.assertEqual(
            arrays["BeamReason"][captured], int(LightBeamStatus.Missing)
        )
        self.assertTrue(np.all(np.isnan(arrays["State"][captured])))
        self.assertTrue(np.all(np.isnan(arrays["SkyJacobian"][captured])))
        self.assertTrue(np.isnan(arrays["AngularDeterminant"][captured]))
        # The launch is still recorded
        self.assertTrue(np.all(np.isfinite(arrays["PixelJacobian"][captured])))
        self.assertTrue(np.all(np.isfinite(arrays["LaunchAxes"][captured])))
        self.assertTrue(np.all(arrays["BeamValid"][~captured]))

        # Poles of a full panorama have no launch axes
        panorama = make_camera(
            projection=SphericalProjection(angular_extent=[360, 180]),
            center_rays=False,
        )
        arrays, _ = read_beams(self.trace_ranks(panorama, 1, "Pole"))
        # Rows 0 and 2 of the 3x3 grid look along +up and -up
        poles = (arrays["RayIndex"] < 3) | (arrays["RayIndex"] > 5)
        npt.assert_array_equal(
            arrays["BeamReason"][poles], int(LightBeamStatus.DegeneratePole)
        )
        self.assertFalse(np.any(arrays["CentralValid"][poles]))
        self.assertTrue(np.all(np.isnan(arrays["LaunchAxes"][poles])))
        self.assertTrue(np.all(np.isnan(arrays["PixelJacobian"][poles])))
        self.assertTrue(np.all(arrays["BeamValid"][~poles]))

        # The escape radius stops the central ray before the target sphere.
        # The crossing takes precedence over the escape radius within an
        # accepted step, so the target must be unreachable: the ray moves
        # radially outward from r = 30 at unit coordinate speed, so within the
        # integration time of 100 it reaches at most r = 130 < 1000. It passes
        # the escape radius 50 at time 20, and steps are clipped to the end
        # time with the escape check after every step, so it stops as escaped
        # whatever steps the integrator takes.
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
            integration_time=100.0,
        )
        escape_file = self.path("Escape.h5")
        trace_beams(
            Minkowski(),
            outward_camera,
            target_radius=1000.0,
            escape_radius=50.0,
            output_file_name=escape_file,
        )
        arrays, _ = read_beams(escape_file)
        self.assertEqual(arrays["RayStatus"][0], int(RayStatus.Escaped))
        self.assertFalse(arrays["CentralValid"][0])
        self.assertEqual(arrays["BeamReason"][0], int(LightBeamStatus.Missing))

    def test_multiple_offsets(self):
        camera = make_camera()
        ray_indices = np.array([4, 4, 4, 5, 3])
        pixel_offsets = np.array(
            [[0.0, 0.0], [1.0, 0.0], [-0.5, 0.25], [0.0, 0.0], [0.5, 0.5]]
        )
        arrays, metadata = trace_beams(
            Minkowski(),
            camera,
            target_radius=TARGET_RADIUS,
            ray_indices=ray_indices,
            pixel_offsets=pixel_offsets,
            background_id="Minkowski",
            output_file_name=self.path("Offsets.h5"),
        )
        self.assertEqual(metadata["NumSamples"], 5)
        npt.assert_array_equal(arrays["RayIndex"], ray_indices)
        npt.assert_array_equal(arrays["SampleId"], [0, 1, 2, 0, 0])
        npt.assert_array_equal(arrays["PixelOffset"], pixel_offsets)
        # The same physical direction gives the same launch and readout
        defaults, _ = trace_beams(
            Minkowski(), camera, target_radius=TARGET_RADIUS
        )
        per_sample = ("RayIndex", "SampleId", "PixelOffset")
        for row in (1, 3):
            self.assert_arrays_equal(
                {name: values[row] for name, values in arrays.items()},
                {name: values[5] for name, values in defaults.items()},
                skip=per_sample,
            )
        # Nominal pixel matrix of the output grid at the displaced center
        (beam,) = trace_light_beams(
            Minkowski(), camera, [[0.5, 1.25]], target_radius=TARGET_RADIUS
        )
        npt.assert_array_equal(
            arrays["PixelJacobian"][2], beam.screen.pixel_jacobian
        )
        npt.assert_array_equal(arrays["SkyJacobian"][2].T, beam.sky_jacobian)
        # Rank independence: the global sample list split over two ranks
        file_names = self.trace_ranks(
            camera,
            2,
            "OffsetRanks",
            ray_indices=ray_indices,
            pixel_offsets=pixel_offsets,
        )
        with h5py.File(file_names[0], "r") as h5file:
            self.assertEqual(h5file[SUBFILE].shape[0], 1)
        split, _ = read_beams(file_names)
        single, _ = read_beams(self.path("Offsets.h5"))
        self.assert_arrays_equal(split, single)
        self.assert_arrays_equal(single, sort_by_key(arrays))
        # Invalid samples
        with self.assertRaisesRegex(Exception, "ray index 9"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                ray_indices=np.array([9]),
            )
        with self.assertRaisesRegex(ValueError, "shape"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                ray_indices=np.array([1, 2]),
                pixel_offsets=np.zeros((3, 2)),
            )
        with self.assertRaisesRegex(ValueError, "ray_indices"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                pixel_offsets=np.zeros((1, 2)),
            )

    def test_old_callers_unchanged(self):
        background = Minkowski()
        camera = make_camera()
        file_name = self.path("Frame.h5")
        expected_results, expected_statuses = trace_frame(
            background, camera, escape_radius=100.0
        )
        result = trace_frame(
            background,
            camera,
            escape_radius=100.0,
            output_file_name=file_name,
            results_subfile_name="Camera/Frame0",
        )
        self.assertIsInstance(result, tuple)
        self.assertEqual(len(result), 2)
        ray_results, ray_statuses = result
        self.assertEqual(ray_results.shape, (9, 7))
        self.assertEqual(ray_statuses.shape, (9,))
        with h5py.File(file_name, "r") as h5file:
            frame_table = h5file["Camera/Frame0.dat"][()]
        # Adding beams to the same file leaves the frame table unchanged
        trace_beams(
            background,
            camera,
            target_radius=TARGET_RADIUS,
            output_file_name=file_name,
        )
        with h5py.File(file_name, "r") as h5file:
            self.assertEqual(
                [
                    str(column)
                    for column in h5file["Camera/Frame0.dat"].attrs["Legend"]
                ],
                [
                    "RayIndex",
                    "Status",
                    "X",
                    "Y",
                    "Z",
                    "Px",
                    "Py",
                    "Pz",
                    "Redshift",
                ],
            )
            npt.assert_array_equal(h5file["Camera/Frame0.dat"][()], frame_table)
            self.assertIn(SUBFILE, h5file)
        # Tracing beams leaves trace_frame unchanged
        ray_results, ray_statuses = trace_frame(
            background, camera, escape_radius=100.0
        )
        npt.assert_array_equal(ray_results, expected_results)
        npt.assert_array_equal(ray_statuses, expected_statuses)

    def test_fingerprint(self):
        camera = make_camera()
        _, metadata = trace_beams(
            Minkowski(),
            camera,
            target_radius=TARGET_RADIUS,
            background_id="Minkowski",
        )
        reference = fingerprint(metadata)
        # Changing the sky alone leaves the fingerprint unchanged
        for sky in ("Checkerboard(16)", "Stars(seed=3)"):
            with_sky = dict(metadata, Sky=sky, SkyRotation=0.25)
            self.assertEqual(fingerprint(with_sky), reference)
            self.assertEqual(beam_cache_key(with_sky), metadata["CacheKey"])
        # ... and so does the partition
        _, rank_metadata = trace_beams(
            Minkowski(),
            camera,
            target_radius=TARGET_RADIUS,
            background_id="Minkowski",
            rank=1,
            num_ranks=2,
        )
        self.assertEqual(fingerprint(rank_metadata), reference)
        # The configuration changes it
        changes = [
            dict(background_id="KerrSchild(M=1)"),
            dict(escape_radius=100.0),
            dict(abs_tol=1e-8),
            dict(stencil_scale=1e-4),
            dict(target_radius=50.0),
        ]
        for change in changes:
            options = dict(
                target_radius=TARGET_RADIUS, background_id="Minkowski"
            )
            options.update(change)
            _, changed = trace_beams(Minkowski(), camera, **options)
            self.assertNotEqual(fingerprint(changed), reference, str(change))
        _, moved = trace_beams(
            Minkowski(),
            make_camera(position=(20.0, 1.0, 0.0)),
            target_radius=TARGET_RADIUS,
            background_id="Minkowski",
        )
        self.assertNotEqual(fingerprint(moved), reference)
        _, regridded = trace_beams(
            Minkowski(),
            make_camera(center_rays=False),
            target_radius=TARGET_RADIUS,
            background_id="Minkowski",
        )
        self.assertNotEqual(fingerprint(regridded), reference)

    def test_background_parameters(self):
        camera = make_camera(resolution=(1, 1))

        def trace(mass, spin, background_id=""):
            arrays, metadata = trace_beams(
                KerrSchild(mass=mass, spin=spin),
                camera,
                target_radius=TARGET_RADIUS,
                background_id=background_id,
            )
            return arrays, metadata

        _, light = trace(1.0, [0.0, 0.0, 0.0])
        self.assertEqual(
            light["Background"],
            "KerrSchild(Mass=1,Spin=[0,0,0],Center=[0,0,0])",
        )
        self.assertTrue(cache_reusable(light))
        self.assertEqual(cache_key(light), beam_cache_key(light))
        self.assertEqual(light["BackgroundBoostX"], 0.0)
        self.assertEqual(
            fingerprint(trace(1.0, [0.0, 0.0, 0.0])[1]), fingerprint(light)
        )
        # Different parameters give different fingerprints, also with the
        # same label
        fingerprints = {
            fingerprint(trace(1.0, [0.0, 0.0, 0.0], "BH")[1]),
            fingerprint(trace(1.5, [0.0, 0.0, 0.0], "BH")[1]),
            fingerprint(trace(1.0, [0.0, 0.0, 0.5], "BH")[1]),
            fingerprint(light),
        }
        self.assertEqual(len(fingerprints), 4)
        heavy_arrays, heavy = trace(1.5, [0.0, 0.0, 0.0])
        with self.assertRaisesRegex(ValueError, "different fingerprint"):
            lookup_samples(
                heavy_arrays,
                heavy,
                [0],
                [0],
                [[0.0, 0.0]],
                expected_fingerprint=fingerprint(light),
            )
        # A background only known by its type can't be reused
        unknown = dict(
            light, Background="ray_tracing::NumericData", CacheReusable=0.0
        )
        self.assertFalse(cache_reusable(unknown))
        self.assertIsNone(fingerprint(unknown))
        with self.assertRaisesRegex(ValueError, "unavailable"):
            lookup_samples(heavy_arrays, unknown, [0], [0], [[0.0, 0.0]])

    def test_refinement_batches(self):
        camera = make_camera()
        quadrants = np.array(
            [[-0.25, -0.25], [0.25, -0.25], [-0.25, 0.25], [0.25, 0.25]]
        )
        level0 = self.trace_ranks(camera, 2, "Level0")
        level1 = self.trace_ranks(
            camera,
            2,
            "Level1",
            ray_indices=np.full(4, 4),
            pixel_offsets=quadrants,
            sample_ids=np.array([1, 2, 3, 4]),
            batch=1,
        )
        level2_offsets = np.array([[-0.375, -0.375], [-0.125, -0.375]])
        level2 = self.trace_ranks(
            camera,
            1,
            "Level2",
            ray_indices=np.array([4, 4]),
            pixel_offsets=level2_offsets,
            sample_ids=np.array([5, 6]),
            batch=2,
        )
        arrays, metadata = read_beams(level2 + level0[::-1] + level1)
        self.assertEqual(len(arrays["RayIndex"]), 15)
        self.assertEqual(metadata["Batches"], [0, 1, 2])
        self.assertEqual(metadata["NumSamples"], 15)
        self.assertNotIn("NumRanks", metadata)
        pixel = arrays["RayIndex"] == 4
        npt.assert_array_equal(arrays["SampleId"][pixel], np.arange(7))
        npt.assert_array_equal(arrays["PixelOffset"][pixel][1:5], quadrants)
        npt.assert_array_equal(arrays["PixelOffset"][pixel][5:], level2_offsets)
        level0_arrays, level0_metadata = read_beams(level0)
        self.assertEqual(fingerprint(metadata), fingerprint(level0_metadata))
        # An independently traced batch gives the same rows
        standalone, _ = trace_beams(
            Minkowski(),
            camera,
            target_radius=TARGET_RADIUS,
            ray_indices=np.array([4, 4]),
            pixel_offsets=level2_offsets,
        )
        for name in ARRAYS:
            if name != "SampleId":
                npt.assert_array_equal(
                    arrays[name][pixel][5:], standalone[name], err_msg=name
                )

        # Cache lookup verifies the fingerprint and the offsets
        rows = lookup_samples(
            arrays,
            metadata,
            [4, 4, 4, 0],
            [3, 9, 0, 0],
            [quadrants[2], [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]],
            expected_fingerprint=fingerprint(level0_metadata),
        )
        self.assertEqual(rows[1], -1)
        self.assertEqual(
            (arrays["RayIndex"][rows[0]], arrays["SampleId"][rows[0]]), (4, 3)
        )
        self.assertEqual(
            (arrays["RayIndex"][rows[2]], arrays["SampleId"][rows[2]]), (4, 0)
        )
        self.assertEqual(arrays["RayIndex"][rows[3]], 0)
        with self.assertRaisesRegex(ValueError, "inconsistent offsets"):
            lookup_samples(arrays, metadata, [4], [3], [quadrants[3]])

        # Identical sample IDs with inconsistent offsets
        with self.assertRaisesRegex(Exception, "inconsistent offsets"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                ray_indices=np.array([4, 4]),
                pixel_offsets=np.array([[0.0, 0.0], [0.5, 0.0]]),
                sample_ids=np.array([1, 1]),
            )
        with self.assertRaisesRegex(Exception, "the same offset"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                ray_indices=np.array([4, 4]),
                pixel_offsets=np.array([[0.5, 0.0], [0.5, 0.0]]),
                sample_ids=np.array([1, 1]),
            )
        with self.assertRaisesRegex(ValueError, "sample_ids"):
            trace_beams(
                Minkowski(),
                camera,
                target_radius=TARGET_RADIUS,
                ray_indices=np.array([4, 4]),
                sample_ids=np.array([1]),
            )
        # ... across batches
        conflicting = self.trace_ranks(
            camera,
            1,
            "Conflicting",
            ray_indices=np.array([4]),
            pixel_offsets=np.array([[0.125, 0.125]]),
            sample_ids=np.array([2]),
            batch=3,
        )
        with self.assertRaisesRegex(ValueError, "inconsistent offsets"):
            read_beams(level0 + level1 + conflicting)
        repeated = self.trace_ranks(
            camera,
            1,
            "Repeated",
            ray_indices=np.array([4]),
            pixel_offsets=quadrants[1:2],
            sample_ids=np.array([2]),
            batch=3,
        )
        with self.assertRaisesRegex(ValueError, "keys .* repeat"):
            read_beams(level0 + level1 + repeated)
        # Automatic IDs of two batches collide
        with self.assertRaisesRegex(ValueError, "repeat"):
            read_beams(
                level0
                + self.trace_ranks(
                    camera,
                    1,
                    "Automatic",
                    ray_indices=np.array([4]),
                    pixel_offsets=np.array([[0.5, 0.5]]),
                    batch=4,
                )
            )

    def test_geometry_checks(self):
        camera = make_camera(
            projection=PerspectiveProjection(opening_angle=[60, 60])
        )
        arrays, metadata = trace_beams(
            KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5]),
            camera,
            target_radius=TARGET_RADIUS,
        )
        validate(arrays, metadata)
        valid = np.nonzero(arrays["BeamValid"])[0]
        self.assertEqual(len(valid), 8)
        row = valid[0]
        n = arrays["SkyDirection"][row]
        npt.assert_allclose(
            np.linalg.norm(arrays["SkyDirection"][valid], axis=1),
            1.0,
            atol=1e-12,
        )

        def modified(**changes):
            result = {name: values.copy() for name, values in arrays.items()}
            for name, change in changes.items():
                change(result[name])
            return result

        # A nearly singular map: large, almost parallel columns with a tiny
        # determinant pass with absolute tolerances
        e1, e2 = oriented_source_basis(n)
        s1 = 1e3 * e1
        s2 = 1e3 * e1 + 1e-9 * e2

        def set_columns(sky_jacobian):
            sky_jacobian[row, :, 0] = s1
            sky_jacobian[row, :, 1] = s2

        def set_determinant(determinant):
            determinant[row] = np.dot(n, np.cross(s1, s2))

        validate(
            modified(
                SkyJacobian=set_columns, AngularDeterminant=set_determinant
            ),
            metadata,
        )

        def scale_row(factor, columns=slice(None)):
            def change(values):
                values[row, columns] *= factor

            return change

        with self.assertRaisesRegex(ValueError, "unit"):
            validate(modified(SkyDirection=scale_row(1.0 + 1e-6)), metadata)

        def tilt(sky_jacobian):
            sky_jacobian[row, :, 1] += 1e-6 * n

        with self.assertRaisesRegex(ValueError, "tangent"):
            validate(modified(SkyJacobian=tilt), metadata)
        with self.assertRaisesRegex(ValueError, "target sphere"):
            validate(
                modified(State=scale_row(1.0 + 1e-6, slice(0, 3))), metadata
            )

        def capture(ray_status):
            ray_status[row] = int(RayStatus.Captured)

        with self.assertRaisesRegex(ValueError, "without escaping"):
            validate(modified(RayStatus=capture), metadata)

        def miss(values):
            values[row] = False

        def no_time(values):
            values[row] = np.nan

        def missing(values):
            values[row] = int(LightBeamStatus.Missing)

        with self.assertRaisesRegex(ValueError, "no escape radius"):
            validate(
                modified(
                    CentralValid=miss,
                    BeamValid=miss,
                    Time=no_time,
                    State=no_time,
                    BeamReason=missing,
                ),
                metadata,
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
