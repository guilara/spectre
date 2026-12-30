# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Exercise the synthetic recipes without full catalogue generation."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from click.testing import CliRunner

from spectre.__main__ import cli
from spectre.IO.StarCatalog import SyntheticCatalog as catalog
from spectre.IO.StarCatalog import SyntheticSky as sky


class TestSyntheticSky(unittest.TestCase):
    def test_polar_spill(self):
        from spectre.IO.StarCatalog import SyntheticPreview as preview

        image = np.zeros((20 + 2 * preview.PADDING, 32, 3))
        preview._deposit_panorama(
            image, np.array([-180.0]), np.array([90.0]), np.ones((1, 3))
        )
        np.testing.assert_allclose(image.sum((0, 1)), 1.0)
        rgb = np.asarray(preview._display(image, True))
        self.assertEqual(rgb.shape, (20, 32, 3))
        self.assertTrue(rgb[0, 0].any() and rgb[0, -1].any())
        self.assertFalse(rgb[-1].any())

    def test_boundaries(self):
        for boundary in range(100000, 20000000, 100000):
            rows = sky.generate_synthetic_sky(
                "v2.1", sky.SEED, boundary - 1, boundary + 1
            )
            for row, index in zip(rows, [boundary - 1, boundary]):
                expected = (
                    index + 17600000 if 2400000 <= index < 3000000 else index
                )
                self.assertEqual(int(row["id"]), sky.ID_BASE + expected)
        mixed = sky.generate_synthetic_sky("v2.1", sky.SEED, 2800000, 2900000)
        np.testing.assert_array_equal(
            mixed["component"], np.repeat([7, 8], [40000, 60000])
        )

    def test_recipes(self):
        for preset in sky.PRESETS:
            for start, name, count in sky.layout(preset):

                def part(lo, hi, seed=sky.SEED):
                    return sky.generate_synthetic_sky(
                        preset, seed, start + lo, start + hi
                    )

                rows = part(0, 211)
                self.assertEqual(
                    rows.tobytes(),
                    part(0, 103).tobytes() + part(103, 211).tobytes(),
                )
                self.assertNotEqual(rows.tobytes(), part(0, 211, 1).tobytes())
                self.assertEqual(int(rows["id"][0]), sky.identity_start(name))
                self.assertEqual(
                    int(part(count - 1, count)["id"][0]),
                    sky.identity_start(name) + count - 1,
                )
                self.assertTrue(
                    (
                        rows["component"] == sky.EXTENDED["names"].index(name)
                    ).all()
                )
                self.assertTrue((rows["id"] >= sky.ID_BASE).all())
                np.testing.assert_allclose(
                    sky.inertial(rows) @ sky.ROTATION,
                    sky.direction(rows["lon"], rows["lat"]),
                    atol=1.0e-14,
                )
                wet = sky.apply_extinction(rows["T"], rows["A"], rows["L"])
                np.testing.assert_array_equal(wet.astype("f4"), rows["XYZ"])
                dry = sky.apply_extinction(rows["T"], 0 * rows["A"], rows["L"])
                np.testing.assert_allclose(dry[:, 1], rows["L"])
                self.assertTrue((wet <= dry + 1.0e-10).all())
        self.assertEqual(sky.RECORD.itemsize, 48)

    def test_spiral(self):
        for edge in (0.75, 0.82, 0.91):
            for h in [np.nextafter(edge, 0), edge, np.nextafter(edge, 1)]:
                t = min(1.0, max(0.0, (h - 0.75) / 0.16))
                self.assertEqual(
                    sky.short_arm_radius_offset(h), 0.18 * (t * t * (3 - 2 * t))
                )
        original, fixed = [
            sky.generate_synthetic_sky(p, sky.SEED, 2400000, 2410000)
            for p in ("v2", "v2.1")
        ]
        draws = sky.Draws(600000000 + np.arange(10000), sky.SEED)
        short = (draws(1) > 0.679) & (draws(1) < 0.91)
        moved = short & (draws(6) > 0.75) & (draws(6) < 0.91)
        self.assertTrue(moved.any())
        np.testing.assert_array_equal(original["lon"] != fixed["lon"], moved)
        for key in sky.RECORD.names:
            if key not in ("lon", "lat"):
                np.testing.assert_array_equal(original[key], fixed[key])
        for start, offset in [
            (2399999, 2399999),
            (2400000, 20000000),
            (2999999, 20599999),
            (3000000, 3000000),
        ]:
            rows = sky.generate_synthetic_sky(
                "v2.1", sky.SEED, start, start + 1
            )
            self.assertEqual(int(rows["id"][0]), sky.ID_BASE + offset)

    def test_cli(self):
        runner = CliRunner()
        with runner.isolated_filesystem():
            config = Path("test.yaml")

            def invoke(*args, code=0):
                result = runner.invoke(cli, ["generate-synthetic-sky", *args])
                self.assertEqual(
                    result.exit_code, code, (result.output, result.exception)
                )

            invoke("--help")
            invoke(code=2)
            self.assertFalse(list(Path(".").iterdir()))
            plan = dict(Version=1, Preset="v2.1", Output="stars", Sample=True)
            for bad in [
                dict(Seed=True),
                dict(Sample="yes"),
                dict(Preset="v3"),
                dict(Extra=1),
                dict(ChunkSize=0),
            ]:
                config.write_text(json.dumps(dict(plan, **bad)))
                invoke(str(config), "--generate", code=2)
            config.write_text(json.dumps(plan))
            invoke(str(config), code=2)
            invoke(str(config), "--dry-run")
            self.assertFalse(Path("stars").exists())
            invoke(str(config), "--generate")
            invoke(str(config), "--verify-only")
            config.write_text(json.dumps(dict(plan, Output="stars/child")))
            invoke(str(config), "--generate", code=5)
            config.write_text(json.dumps(plan))
            invoke(str(config), "--generate", code=5)
            invoke(str(config), "--resume", code=5)
            root = Path("stars")
            recipe = catalog.Recipe("v2.1", True)
            for name, n in [("globular", 1400), ("open-cluster", 600)]:
                self.assertEqual(
                    sum(map(len, catalog.stream(root, recipe, only=[name]))), n
                )
            block = root / "028.bin"
            data = block.read_bytes()
            block.write_bytes(data[:-1])
            invoke(str(config), "--verify-only", code=5)
            block.write_bytes(data)
            (root / "sample.json").write_bytes(b"{}")
            invoke(str(config), "--verify-only", code=5)

    def test_resume(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "stars"
            recipe = catalog.Recipe("v2", True)
            generate = sky.generate_synthetic_sky

            def interrupt(*args):
                if args[2] >= sky.BLOCK_SIZE:
                    raise InterruptedError()
                return generate(*args)

            with patch.object(sky, "generate_synthetic_sky", interrupt):
                with self.assertRaises(InterruptedError):
                    catalog.write_catalogue(root, recipe)
            self.assertFalse((root / "sample.complete").exists())
            with self.assertRaises(catalog.IntegrityError):
                catalog.write_catalogue(
                    root, catalog.Recipe("v2.1", True), resume=True
                )
            catalog.write_catalogue(root, recipe, resume=True)
            self.assertEqual(
                sum(map(len, catalog.stream(root, recipe))), 200000
            )


if __name__ == "__main__":
    unittest.main()
