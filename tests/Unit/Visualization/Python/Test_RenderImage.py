# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent Image 1.0 fixture checked by the native reader."""

import hashlib
import math
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
from click.testing import CliRunner
from PIL import Image

import spectre
from spectre.Visualization.RenderImage import render_image_command

FRAME = 2**53 + 17


def checksum(arrays):
    value = 14695981039346656037
    for array in arrays:
        for byte in array.tobytes():
            value = ((value ^ byte) * 1099511628211) % 2**64
    return value


def write(path, fields):
    with h5py.File(path, "x") as file:
        for name, values in fields.items():
            file[name] = values


BACKGROUNDS = [
    "UniformWhite",
    "CelestialDirection",
    "BlackWhiteCheckerboard",
    "AnalyticGalacticPlane",
    "ColoredCheckerboard",
]


def fixture(root, legacy=False, bad=None, frame=FRAME, mask=15, reverse=False):
    if legacy:
        root /= (
            Path("run-61/camera-62/sequence-63")
            / f"frame-{frame}"
            / "exposure-696e7374616e74/pass-636f72726563746564"
        )
    else:
        root /= f"b/frame-{frame:06d}"
    directory = root / "attempt-7"
    directory.mkdir(parents=True)
    fields = {}

    def number(key, value):
        fields[key] = np.atleast_1d(np.array(value, "<u8"))

    def label(key, value):
        fields[key] = np.array([value], "S256")

    for key, value in zip(
        "ImageMajor ImageMinor Width Height Frame Generation Attempt TileSide"
        " Nodes".split(),
        [1, int(mask != 15), 5, 3, frame, 4, 7, 2, 3],
    ):
        number(key, value)
    fields["CoordinateTime"] = np.array([1.0], "<f8")
    number("HasProperTime", 0)
    for key, value in zip(
        "Run Camera Sequence Exposure Pass Configuration Observer Projection"
        " Model Selection LengthUnit ClockOrigin Legacy OmegaUnit".split(),
        [
            "a",
            "b",
            "c",
            "instant",
            "corrected",
            "test",
            "static",
            "clip",
            "Diffuse-Synthetic-v1",
            "unavailable",
            "M",
            "",
            "test",
            "sr",
        ],
    ):
        label(key, value)
    labels = (
        "white dirR dirG dirB checker bandR bandG bandB coloredR coloredG"
        " coloredB".split()
    )
    indices = [
        i
        for i, bit in enumerate([1, 2, 2, 2, 4, 8, 8, 8, 16, 16, 16])
        if mask & bit
    ]
    if reverse:
        indices.reverse()
    number("Channels", len(indices))
    for i, index in enumerate(indices):
        name = labels[index]
        for key, value in zip(
            ("Name", "Unit", "Space", "Role"),
            (name, "model", "linear", "component"),
        ):
            label(f"{key}{i}", value)
    if mask != 15:
        public = [name for j, name in enumerate(BACKGROUNDS) if mask & (1 << j)]
        label("Backgrounds", ",".join(public))
    owners = [1, 0, 1, 0, 1, 0]
    number("VisibleKeys", 0)
    number("ExteriorKeys", 0)
    number("Tiles", 6)
    number("Owners", owners)
    identity = checksum(fields.values())
    receipts = []
    # Canonical per-node order, deliberately interleaved spatially.
    for node in range(2):
        columns = {}
        rows = []
        start = 0
        for tile, owner in enumerate(owners):
            if node != owner:
                continue
            x, y = 2 * (tile % 3), 2 * (tile // 3)
            w, h = min(2, 5 - x), min(2, 3 - y)
            j = np.arange(15).reshape(3, 5)[y : y + h, x : x + w].ravel()
            u = (j == 1) * 0.5
            means = np.column_stack(
                (
                    np.where(j < 2, 0.5, 1.0),
                    j / 16,
                    (j % 5) / 4,
                    (j // 5) / 2,
                    (j % 2) * 0.25,
                    j * 0 + 2.0,
                    j * 0 + 1.0,
                    j * 0 - 1.0,
                    j * 0 + 0.25,
                    j * 0 + 0.5,
                    j * 0 + 0.75,
                )
            )
            means = means[:, indices]
            if bad == "nan" and tile == 5:
                means[0, 0] = np.nan
            absent = (j == 0) * 0.5
            data = dict(
                Omega=np.full(len(j), 0.01),
                Unknown=u,
                Causes=np.where(u > 0, 768, 512).astype("<u2"),
                Means=means.ravel(),
                Assessment=np.column_stack(
                    (1 - u - absent, absent, u, u * 0)
                ).ravel(),
            )
            for key, values in data.items():
                columns.setdefault(key, []).extend(values)
            if tile == 5 and bad == "overlap":
                x -= 1
            rows.extend(
                [tile, x, y, w, h, start, len(j), checksum(data.values())]
            )
            start += len(j)
        header = dict(
            Identity=np.array([identity], "<u8"),
            Node=np.array([node], "<u8"),
            Rectangles=np.array(rows, "<u8"),
        )
        receipts.extend(
            [node, len(rows) // 8, start, checksum(header.values())]
        )
        write(directory / f"pack-{node}.h5", {**header, **columns})
    number("Packs", receipts + [2, 0, 0, 0])
    number("ManifestChecksum", checksum(fields.values()))
    write(root / "frame.h5", fields)
    os.link(root / "frame.h5", directory / "pending.h5")
    return root / "frame.h5"


def encode(x):
    y = 12.92 * x if x <= 0.0031308 else 1.055 * x ** (1 / 2.4) - 0.055
    return math.floor(255 * y + 0.5)


class TestRenderImage(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.path = fixture(self.root)
        self.pack = self.path.parent / "attempt-7" / "pack-1.h5"
        self.output = self.root / "image.png"
        self.runner = CliRunner()

    def invoke(self, path, *args):
        return self.runner.invoke(
            render_image_command, [str(path), "-o", str(self.output), *args]
        )

    def pixels(self, *args, path=None):
        result = self.invoke(path or self.path, *args)
        self.assertEqual(result.exit_code, 0, (result.output, result.exception))
        self.assertIn(str(FRAME), result.output)
        self.assertIn("unknown_pixels=1", result.output)
        with Image.open(self.output) as image:
            self.assertEqual(image.size, (5, 3))
            data = np.array(image)
        self.output.unlink()
        return data

    def test_stellar_pixels(self):
        from spectre.Visualization.RenderImage import _pixels

        # A clear black pixel and a flagged white pixel distinguish
        # independent support from a brightness test.
        data = {
            "Support": np.array([0, 4]),
            "IntegratedXYZ": np.array([0, 0, 0, 0.95047, 1, 1.08883]),
        }
        for channel in ("stars", "support"):
            pixels, count = _pixels(
                data,
                0,
                2,
                channel,
                channel == "stars",
                0,
                "linear",
                {"stars": [0, 1, 2]},
                3,
            )
            self.assertEqual(count, 1)
            expected = (
                [[0, 0, 0, 255], [255, 255, 255, 0]]
                if channel == "stars"
                else [[255], [0]]
            )
            np.testing.assert_array_equal(pixels, expected)
        self.reject(self.path, "--channel", "support")

    def test_grouped(self):
        exe = Path(spectre.__file__).resolve().parents[2] / "TestScreenImage"
        for mask in range(1, 32):
            source = fixture(
                self.root / f"flat-{mask}", mask=mask, reverse=mask != 15
            )
            dest = self.root / f"grouped-{mask}"
            subprocess.run(
                [exe, "republish", source, dest],
                check=True,
                capture_output=True,
            )
            path = dest / "frame.h5"
            listing = self.runner.invoke(
                render_image_command, [str(path), "--list-backgrounds"]
            )
            names = [
                name for i, name in enumerate(BACKGROUNDS) if mask & (1 << i)
            ]
            self.assertEqual(listing.output.splitlines(), names)
            for name in [*names, "unknown"]:
                args = ["--channel", name]
                if name != "unknown":
                    args.append("--strict")
                np.testing.assert_array_equal(
                    self.pixels(*args, path=source),
                    self.pixels(*args, path=path),
                )
        with h5py.File(path, "r+") as f:
            rows = f["Channels/Descriptors"][:]
            rows["Background"][0] = b"UniformWhite"
            f["Channels/Descriptors"][:] = rows
        self.reject(path)

    def test_subsets(self):
        channels = BACKGROUNDS
        full = fixture(self.root / "full", mask=31)
        reference = [
            self.pixels("--channel", name, "--strict", path=full)
            for name in channels
        ]
        for selection in (16, 20, 31):
            reordered = fixture(
                self.root / f"reverse-{selection}", mask=selection, reverse=True
            )
            for i, name in enumerate(channels):
                if selection & (1 << i):
                    np.testing.assert_array_equal(
                        self.pixels(
                            "--channel", name, "--strict", path=reordered
                        ),
                        reference[i],
                    )
        for mask in range(1, 32):
            path = fixture(self.root / str(mask), mask=mask)
            listing = self.runner.invoke(
                render_image_command, [str(path), "--list-channels"]
            )
            self.assertEqual(listing.exit_code, 0, listing.output)
            self.assertIn("unknown", listing.output)
            public = self.runner.invoke(
                render_image_command, [str(path), "--list-backgrounds"]
            )
            self.assertEqual(public.exit_code, 0, public.output)
            self.assertEqual(
                public.output.splitlines(),
                [name for i, name in enumerate(channels) if mask & (1 << i)],
            )
            self.assertFalse(self.output.exists())
            for i, name in enumerate(channels):
                self.assertEqual(name in listing.output, bool(mask & (1 << i)))
                if mask & (1 << i):
                    np.testing.assert_array_equal(
                        self.pixels("--channel", name, "--strict", path=path),
                        reference[i],
                    )
            if mask == 16:
                result = self.invoke(path, "--channel", "checker")
                self.assertNotEqual(result.exit_code, 0)
                self.assertIn("ColoredCheckerboard", result.output)
                self.assertFalse(self.output.exists())
        for key, value in (
            ("Channels", 12),
            ("ImageMinor", 0),
            ("Name1", b"white"),
            ("Backgrounds", b"UniformWhite"),
        ):
            with h5py.File(path, "r+") as f:
                old = f[key][0]
                f[key][0] = value
            self.reject(path)
            with h5py.File(path, "r+") as f:
                f[key][0] = old
        with h5py.File(path.parent / "attempt-7" / "pack-0.h5", "r+") as f:
            f["Means"][0] = 42.0
        self.reject(path)

    def test_layout(self):
        legacy = fixture(self.root, True)
        fixture(self.root, frame=0)
        expected = [
            [
                [encode((5 * y + x) / 16), encode(x / 4), encode(y / 2)]
                for x in range(5)
            ]
            for y in range(3)
        ]
        for path in (legacy, self.path.parent):
            np.testing.assert_array_equal(self.pixels(path=path), expected)

    def test_signal(self):
        white = self.pixels("--channel", "white")
        self.assertEqual(white[0, :2].tolist(), [188, 188])
        strict = self.pixels("--channel", "white", "--strict")
        self.assertEqual(strict[0, :2].tolist(), [[188, 255], [188, 0]])
        checker = self.pixels("--channel", "checker", "--strict")
        self.assertEqual(checker[0, 0].tolist(), [0, 255])
        self.assertEqual(
            self.pixels("--channel", "band")[0, 0].tolist(), [255, 188, 0]
        )
        mapped = self.pixels(
            "--channel", "band", "--exposure", "-2", "--tone-map", "asinh"
        )
        peak = math.asinh(5) / math.asinh(10)
        self.assertEqual(
            mapped[0, 0].tolist(), [encode(peak), encode(peak / 2), 0]
        )

    def test_fractions(self):
        for name, expected in {
            "unknown": [0, 128, 0],
            "coverage": [255, 128, 255],
            "crossing": [128, 128, 255],
            "model-absent": [128, 0, 0],
            "numerical-miss": [0, 128, 0],
            "incomplete": [0, 0, 0],
        }.items():
            self.assertEqual(
                self.pixels("--channel", name)[0, :3].tolist(), expected
            )

    def reject(self, path, *args):
        def snapshot():
            return {
                p: hashlib.sha256(p.read_bytes()).digest()
                for p in self.root.rglob("*")
                if p.is_file()
            }

        before = snapshot()
        result = self.invoke(path, *args)
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("Error", result.output)
        self.assertEqual(before, snapshot())

    def test_failures(self):
        for args in (
            ("--channel", "stars"),
            ("--tone-map", "auto"),
            ("--exposure", "nan"),
            ("--exposure", "33"),
            ("--channel", "coverage", "--strict"),
        ):
            self.reject(self.path, *args)
        for path in (
            self.pack,
            self.pack.parent / "pending.h5",
            self.pack.parent,
            self.root,
        ):
            self.reject(path)
        for name in ("nan", "overlap"):
            self.reject(fixture(self.root / name, bad=name))
        for path, key in (
            (self.path, "ImageMajor"),
            (self.path, "ManifestChecksum"),
            (self.pack, "Identity"),
            (self.pack, "Omega"),
        ):
            with h5py.File(path, "r+") as f:
                old = f[key][0]
                f[key][0] = 0.02 if key == "Omega" else 0
            self.reject(self.path)
            with h5py.File(path, "r+") as f:
                f[key][0] = old
        self.pack.write_bytes(b"truncated")
        self.reject(self.path)
        self.pack.unlink()
        self.reject(self.path)

    def test_no_clobber(self):
        with patch("os.link", side_effect=FileExistsError("collision")):
            self.reject(self.path)
        self.output.write_bytes(b"keep")
        self.reject(self.path)
        self.output.unlink()
        os.link(self.pack, self.output)
        self.reject(self.path)
        self.output.unlink()
        self.output.symlink_to(self.path)
        self.reject(self.path)
        self.output = self.path
        self.reject(self.path)


if __name__ == "__main__":
    unittest.main()
