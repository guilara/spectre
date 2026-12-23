# Distributed under the MIT License.
# See LICENSE.txt for details.

import math
import unittest

import numpy as np

import spectre.RayTracer as rt


class TestDiffuse(unittest.TestCase):
    def test_positional_sampling(self):
        # The original unnamed arguments remain positional.
        with self.assertRaises(TypeError):
            rt.C8(width=1, height=1, panorama=False, focal=0.5)
        grid = rt.C8(1, 1, False, 0.5)
        with self.assertRaises(TypeError):
            grid.positions(start=0, count=8, threads=1)
        points = grid.positions(0, 8, 1)
        self.assertEqual(points.shape, (8, 2))
        self.assertTrue(points.flags.owndata)
        self.assertTrue(np.all((points >= 0) & (points < 1)))
        points[:] = -1
        self.assertTrue(np.all(grid.positions(0, 8, 1) >= 0))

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
            if width == 7:
                # A partial tile starts away from both image axes and spans
                # the boundary between the two source blocks.
                tile = identity.gather(
                    tile=(4, 2, 2, 3), blocks=blocks, threads=2
                )
                for field in ("Z", "members", "intensity", "flux"):
                    np.testing.assert_array_equal(
                        tile[field], result[field][[18, 19, 25, 26, 32, 33]]
                    )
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

    def test_physical_fallback(self):
        sessions = []
        for up in ([0.0, 0.0, 1.0], [0.0, -1.0, 0.0]):
            camera = rt.Camera(
                position=[0.0, 0.0, 0.0],
                focus=[1.0, 0.0, 0.0],
                up=up,
                projection=rt.SphericalProjection(
                    angular_extent=[360.0, 180.0]
                ),
                resolution=[256, 128],
                center_rays=True,
                start_time=0.0,
                interval=0.0,
                num_frames=1,
                integration_time=100.0,
            )
            sessions.append(rt.TraceSession(rt.Minkowski(), camera, 20.0))
        primary, polar = sessions
        self.assertNotEqual(primary.ray_key, polar.ray_key)
        grid = rt.C8(4096, 2048, True, 0.0)
        identity = rt.DirectionId(
            grid, "flat", primary.ray_key, polar.ray_key, False
        )
        count = 4096 * 8
        indices = [8, count - 1]
        # Each packed row ends in three native doubles after the owner,
        # decision and origin. The trailing checksum occupies eight bytes.
        layout = np.dtype(
            [
                ("owner", "=u8"),
                ("decision", "u1"),
                ("origin", "u1"),
                ("n", "=f8", (3,)),
            ]
        )
        for row in (0, 1024):
            decisions = np.full(count, -4, np.int32)
            origin = np.full(count, 4, np.uint8)
            decisions[indices] = [-2, -3]
            origin[3] = 1
            decisions[3] = 1
            directions = np.zeros((count, 3))
            directions[3, 0] = 1.0
            block = rt.DirectionBlock(
                identity,
                row,
                np.arange(count, dtype=np.uintp),
                decisions,
                origin,
                directions,
            )
            before = block.pack()
            with self.assertRaises(ValueError):
                rt.resolve_c8(block, primary, True)
            first = rt.resolve_c8(block, primary, False)
            self.assertEqual(first.pack() == before, row == 0)
            resolved = rt.resolve_c8(first, polar, True)
            data = resolved.pack()
            self.assertEqual(block.pack(), before)
            values = np.frombuffer(
                data[-count * layout.itemsize - 8 : -8], dtype=layout
            )
            np.testing.assert_equal(values["origin"][indices], [2, 2])
            np.testing.assert_equal(values["decision"][indices], [2, 1])
            np.testing.assert_equal(values["owner"][indices], indices)
            np.testing.assert_equal(values["n"][3], [1.0, 0.0, 0.0])
            np.testing.assert_equal(values["origin"][3:5], [1, 4])
            for index in indices:
                x, y = grid.positions(row * count + index, 1, 1)[0]
                lon = np.pi * (x / 2048.0 - 1.0)
                lat = np.pi * (0.5 - y / 2048.0)
                expected = [
                    np.cos(lon) * np.cos(lat),
                    -np.sin(lon) * np.cos(lat),
                    np.sin(lat),
                ]
                np.testing.assert_allclose(
                    values["n"][index], expected, rtol=0, atol=2.0e-13
                )

    def test_mixed_tile(self):
        grid = rt.C8(1, 1, False, 2.0)
        identity = rt.DirectionId(grid, "flat", "primary", "", True)
        owner = np.arange(8, dtype=np.uintp)
        directions = np.eye(3)[owner % 3]
        decision = np.array([0, 1, 1, 1, 0, 1, 1, 1], np.int32)
        origin = decision.astype(np.uint8)
        with self.assertRaisesRegex(ValueError, "direction arrays"):
            rt.DirectionBlock(
                identity, 0, owner, decision, origin[:-1], directions
            )
        with self.assertRaises(TypeError):
            rt.DirectionBlock(
                identity, 0, owner, decision, origin, directions[::-1]
            )
        block = rt.DirectionBlock(
            identity, 0, owner, decision, origin, directions
        )
        pos = grid.positions(0, 8, 1)
        w = np.exp(-np.sum((pos - 0.5) ** 2, axis=1))
        expected = (0.5 + 0.4 * directions).T @ (w * decision) / sum(w)
        decision[0] = -4
        origin[0] = 4
        unknown = rt.DirectionBlock(
            identity, 0, owner, decision, origin, directions
        )
        directions[:] = np.nan
        pixel = identity.gather((0, 0, 1, 1), [block.shade(1)], audit=True)
        self.assertAlmostEqual(pixel["Z"][0], sum(w))
        self.assertAlmostEqual(pixel["fractions"][0, 0], (w[0] + w[4]) / sum(w))
        np.testing.assert_allclose(pixel["intensity"][0, 1:4], expected)
        np.testing.assert_allclose(pixel["flux"][0, 1:4], expected / 4)
        missing = identity.gather((0, 0, 1, 1), [unknown.shade(1)])
        self.assertAlmostEqual(missing["fractions"][0, 4], w[0] / sum(w))
        self.assertTrue(np.isnan(missing["intensity"]).all())
        self.assertTrue(np.isnan(missing["flux"]).all())


if __name__ == "__main__":
    unittest.main()
