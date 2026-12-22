# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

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

    def test_cache(self):
        self.assertEqual(
            beams.cache_key(dict(Z=2, A=True, SkyFile="x")), "A=1\nZ=2\n"
        )
        self.assertFalse(beams.cache_reusable({}))
        self.assertIsNone(beams.fingerprint({}))
        metadata = dict(CacheReusable=1, Mass=1.0, Spin=0.1)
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
