# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np
import numpy.testing as npt

from spectre.RayTracer import ReadBeams as beams


class TestReadBeams(unittest.TestCase):
    def test_basis(self):
        n = np.array([[0, 0, 1], [0, 0, -1], [1, 0, 0]])
        first, second = beams.oriented_source_basis(n)
        npt.assert_equal(first, [[1, 0, 0], [1, 0, 0], [0, 1, 0]])
        npt.assert_equal(second, [[0, 1, 0], [0, -1, 0], [0, 0, 1]])
        # Reversing the source normal reverses the second row only.
        arrays = dict(
            SkyDirection=n[:2],
            SkyJacobian=np.tile(
                [[2.0, 1.0], [0.0, 3.0], [9.0, 8.0]], (2, 1, 1)
            ),
        )
        npt.assert_equal(
            beams.angular_jacobian(arrays),
            [[[2, 1], [0, 3]], [[2, 1], [0, -3]]],
        )

    def test_corrupt_table(self):
        metadata = dict(
            Rank=0,
            NumRanks=1,
            NumSamples=1,
            Batch=3,
            NumRays=2,
            SchemaVersion=beams.SCHEMA_VERSION,
            TargetRadius=10.0,
            EscapeRadius=30.0,
        )
        metadata["CacheKey"] = beams.cache_key(metadata)
        row = dict(
            RayIndex=1,
            SampleId=4,
            OffsetRight=0.25,
            OffsetDown=-0.125,
            RayStatus=1,
            CentralValid=1,
            BeamValid=1,
            Time=-10,
            Z=10,
            Nz=1,
            Sx1=2,
            Sx2=1,
            Sy2=-3,
            AngularDeterminant=-6,
            C1Right=1,
            C2Forward=1,
            NuUp=1,
            A11=2,
            A12=3,
            A21=5,
            A22=7,
        )

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "rank.h5"
            with h5py.File(path, "w") as file:
                table = file.create_dataset(
                    "Beams/Frame0.dat",
                    data=[[float(row.get(k, 0)) for k in beams.LEGEND]],
                )
                table.attrs.update(metadata)
                table.attrs["Legend"] = beams.LEGEND
            arrays, info = beams.read_beams(path)
            self.assertEqual(info["Batches"], [3])
            npt.assert_array_equal(arrays["PixelOffset"], [[0.25, -0.125]])
            npt.assert_array_equal(arrays["PixelJacobian"], [[[2, 3], [5, 7]]])
            npt.assert_array_equal(
                arrays["SkyJacobian"], [[[2, 1], [0, -3], [0, 0]]]
            )
            npt.assert_array_equal(arrays["AngularDeterminant"], [-6])
            angular = beams.angular_jacobian(arrays)[0]
            pixel = arrays["PixelJacobian"][0]
            npt.assert_equal(angular, [[2, 1], [0, -3]])
            npt.assert_equal(angular @ pixel, [[9, 13], [-15, -21]])
            npt.assert_allclose(
                np.linalg.det([angular, pixel, angular @ pixel]),
                [-6, -1, 6],
                rtol=1.0e-13,
            )
            before = path.read_bytes()
            for field, value in dict(
                Rank=0.5,
                Batch=3.5,
                NumRanks=0,
                RayIndex=1.25,
                SampleId=-1,
                BeamValid=2,
                RayStatus=1.5,
                OffsetDown=np.inf,
                Nx=np.nan,
                NuUp=np.nan,
            ).items():
                with self.subTest(field=field):
                    path.write_bytes(before)
                    with h5py.File(path, "r+") as file:
                        table = file["Beams/Frame0.dat"]
                        if field in metadata:
                            table.attrs[field] = value
                        else:
                            table[0, beams.LEGEND.index(field)] = value
                    with self.assertRaises(ValueError):
                        beams.read_beams(path)

    def test_cache(self):
        self.assertEqual(
            beams.cache_key(dict(Z=2, A=True, SkyFile="x")), "A=1\nZ=2\n"
        )
        self.assertFalse(beams.cache_reusable({}))
        self.assertIsNone(beams.fingerprint({}))
        self.assertFalse(beams.cache_reusable(dict(CacheReusable=1)))
        metadata = dict(
            CacheReusable=1,
            Mass=1.0,
            Spin=0.1,
            Background="Minkowski",
            BackgroundType=(
                "ray_tracing::WrappedGr<gr::Solutions::Minkowski<3ul> >"
            ),
        )
        kerr = dict(
            metadata,
            BackgroundType="ray_tracing::WrappedGr<gr::Solutions::KerrSchild>",
            Background="KerrSchild(Mass=1,Spin=[0,0,0],Center=[0,0,0])",
        )
        self.assertIsNone(beams.fingerprint(kerr))
        kerr.update(
            BackgroundBoostX=0.0, BackgroundBoostY=0.0, BackgroundBoostZ=0.0
        )
        self.assertIsNotNone(beams.fingerprint(kerr))
        self.assertIsNone(
            beams.fingerprint(dict(kerr, BackgroundBoostZ=np.nan))
        )
        self.assertIsNone(
            beams.fingerprint(dict(kerr, Background="KerrSchild(Mass=1)"))
        )
        for field in ("BackgroundBoostY", "CameraVelocityX", "Epoch"):
            changed = dict(kerr, **{field: 0.125})
            self.assertNotEqual(
                beams.fingerprint(kerr), beams.fingerprint(changed)
            )
            changed["CacheKey"] = beams.cache_key(kerr)
            self.assertIsNone(beams.fingerprint(changed))
        digest = beams.fingerprint(metadata)
        self.assertIsNotNone(digest)
        self.assertEqual(beams.fingerprint(dict(metadata, SkyFile="y")), digest)
        self.assertNotEqual(beams.fingerprint(dict(metadata, Mass=2)), digest)
        rows = dict(
            RayIndex=np.array([5, 3, 5]),
            SampleId=np.array([2, 1, 0]),
            PixelOffset=np.array([[0.0, 0.25], [0.0, 0.0], [0.5, 0.0]]),
        )
        npt.assert_equal(beams.sort_by_key(rows)["SampleId"], [1, 0, 2])
        args = ([5, 4, 5], [0, 0, 0], [[0.5, 0.0], [0.0, 0.0], [0.5, 0.0]])
        npt.assert_equal(
            beams.lookup_samples(rows, metadata, *args, digest), [2, -1, 2]
        )
        for invalid in (-1, 1.25, np.nan, np.inf, 2**53, 2**53 + 1, 2**64 - 1):
            with self.assertRaisesRegex(ValueError, "SampleId"):
                beams.lookup_samples(rows, metadata, [5], [invalid], [[0, 0]])
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            beams.lookup_samples(rows, metadata, *args, "stale")
        with self.assertRaisesRegex(ValueError, "inconsistent offsets"):
            beams.lookup_samples(rows, metadata, [5], [0], [[0.0, 0.0]])
        with self.assertRaisesRegex(ValueError, "same number"):
            beams.lookup_samples(rows, metadata, [], [0], [])
        with self.assertRaisesRegex(ValueError, "unavailable"):
            beams.lookup_samples(rows, {}, *args)


if __name__ == "__main__":
    unittest.main()
