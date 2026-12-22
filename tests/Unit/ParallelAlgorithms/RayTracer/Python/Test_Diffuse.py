# Distributed under the MIT License.
# See LICENSE.txt for details.

import math
import unittest

import numpy as np

import spectre.RayTracer as rt


class TestDiffuse(unittest.TestCase):
    def test_shared(self):
        grid = rt.C8(4096, 2048, True, 0.0)
        last = 4096 * 2048 * 8 - 1
        np.testing.assert_array_equal(
            grid.positions(last, 1, 1),
            [[4095 + 0.06102147465571761, 2047 + 0.397531570866704]],
        )
        p = grid.positions(32760, 32, 1)
        np.testing.assert_array_equal(p[8:], grid.positions(32768, 24, 2))
        self.assertEqual(grid.positions(0, 0, 1).shape, (0, 2))
        id1 = rt.DirectionId(grid, "mesh", "base", "polar", True)
        keys = np.array([last, 1024 * 32768, 0, last], dtype=np.uint64)
        with self.assertRaises(TypeError):
            id1.encode(keys[::2])
        with self.assertRaises(TypeError):
            id1.encode(keys.astype(np.int32))
        with self.assertRaisesRegex(ValueError, "vector"):
            id1.encode(keys.reshape(2, 2))
        parent, offsets, roll = id1.encode(keys)
        np.testing.assert_array_equal(roll, [1, 0, 1, 1])
        np.testing.assert_array_equal(offsets[0], offsets[-1])
        self.assertEqual(parent[0], parent[-1])
        with self.assertRaises(ValueError):
            rt.DirectionId(grid, "mesh", "base", "base", True).encode(keys)

    def test_colors(self):
        source = np.array([[2.0, 3.0, 6.0]]) / 7.0
        result = rt.diffuse_skies(source)
        source[:] = 0.0
        self.assertEqual(result.shape, (1, 8))
        self.assertEqual(result.dtype, np.float64)
        np.testing.assert_allclose(
            result[0, :4], [1.0, 0.5 + 0.8 / 7, 0.5 + 1.2 / 7, 0.5 + 2.4 / 7]
        )
        with self.assertRaises(ValueError):
            rt.diffuse_skies(np.zeros((2, 2)))
        with self.assertRaises(ValueError):
            rt.display_diffuse(np.array([np.nan]))
        rgb = rt.display_diffuse(np.array([[-1.0, 0.25, 2.0]]))
        self.assertEqual(rgb.dtype, np.uint8)
        np.testing.assert_equal(rgb, [[0, 128, 255]])

    def test_tiles(self):
        for width in [1, 3, 7]:
            height = 5
            grid = rt.C8(width, height, True, 0.0)
            identity = rt.DirectionId(grid, "mesh", "base", "roll", True)
            count = width * height * 8
            owner = np.arange(count, dtype=np.uintp)
            decision = np.ones(count, dtype=np.int32)
            origin = np.ones(count, dtype=np.uint8)
            direction = np.tile([1.0, 0.0, 0.0], (count, 1))
            direction[-1] = [-1.0, 0.0, 0.0]

            def make(a, b):
                return rt.DirectionBlock(
                    identity,
                    a // (width * 8),
                    owner[a:b],
                    decision[a:b],
                    origin[a:b],
                    direction[a:b],
                )

            split = width * 8 * 3
            one = make(0, split)
            data = one.pack()
            other = make(split, count).shade(1)
            blocks = [
                other,
                rt.DirectionBlock.unpack(identity, 0, data).shade(1),
            ]
            direction[:] = np.nan
            result = identity.gather((0, 0, width, height), blocks)
            p = grid.positions(0, count, 1)
            for y in range(height):
                for x in range(width):
                    dx = abs(p[:, 0] - x - 0.5)
                    r = (
                        np.minimum(dx, width - dx) ** 2
                        + (p[:, 1] - y - 0.5) ** 2
                    )
                    z = math.fsum(math.exp(-t) for t in r if t <= 4)
                    i = y * width + x
                    self.assertAlmostEqual(z, result["Z"][i], places=12)
                    self.assertEqual(result["members"][i], np.sum(r <= 4))
                    self.assertEqual(result["intensity"][i, 0], 1.0)
                    solid_angle = (
                        2
                        * math.pi**2
                        * math.sin(math.pi * (y + 0.5) / height)
                        / (width * height)
                    )
                    self.assertAlmostEqual(
                        result["flux"][i, 0], solid_angle, places=13
                    )
                    self.assertAlmostEqual(
                        result["intensity"][i, 1],
                        0.9
                        - (0.8 * math.exp(-r[-1]) / z if r[-1] <= 4 else 0.0),
                    )
            with self.assertRaises(ValueError):
                identity.gather((0, 0, width, height), blocks + blocks)
            with self.assertRaises(ValueError):
                identity.gather((0, 0, width, height), [other])
            with self.assertRaises(ValueError):
                rt.DirectionBlock.unpack(identity, 0, data[:-1])
            stale = rt.DirectionId(grid, "mesh", "base", "different", True)
            with self.assertRaises(ValueError):
                rt.DirectionBlock.unpack(stale, 0, data)
            with self.assertRaises(ValueError):
                make(0, count)
            np.testing.assert_array_equal(
                rt.display_diffuse(np.array([0.0, 0.25, 1.0])), [0, 128, 255]
            )


if __name__ == "__main__":
    unittest.main()
