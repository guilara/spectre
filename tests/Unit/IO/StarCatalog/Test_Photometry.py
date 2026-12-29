# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline synthetic native catalogue and exhaustive unity controls."""

import math
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
from pathlib import Path
from unittest.mock import patch

import Test_Catalog as catalog

from spectre.IO.StarCatalog import Gaia
from spectre.IO.StarCatalog import Photometry as photo

NATIVE, BUILDER = sys.argv[1:3]


def exhaustive(g, b, r):
    candidates = []
    for s in range(62):
        a = (s % 31) / 10
        logs = (math.log(g), math.log(b) - a, math.log(r) + a)
        mean = math.fsum(logs) / 3
        score = math.fsum((x - mean) ** 2 for x in logs) + a * 1e-6
        candidates.append((score, s, mean))
    return min(candidates)


class TestPhotometry(unittest.TestCase):
    def test_product(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base = root / "base"
            output = root / "output"
            cal = root / "bundle"
            module = [
                sys.executable,
                "-m",
                "spectre.IO.StarCatalog.Photometry",
                cal,
            ]
            subprocess.run([*module, "--init", "synthetic"], check=True)
            nan = math.nan
            bands = [
                (2.0, 2.0, 2.0, 0),
                (0.0, 1.0, 1.0, 0),
                (-1.0, 1.0, 1.0, 0),
                (nan, 1.0, 1.0, 16),
                (1.0, nan, 2.0, 32),
                (2.0, 0.0, nan, 64),
                (1.0, math.exp(3), math.exp(-3), 0),
                (0.001, 10.0, 10.0, 0),
                (1.0, 1.0, -2.0, 0),
                (1.0, nan, nan, 96),
                (1.0, 1.0e-4, 3.0, 0),
            ]
            bands.extend(
                (1.0, math.exp(k / 100), math.exp(-k / 100), 0)
                for k in range(0, 301, 7)
            )
            rows = []
            for i, (g, b, r, mask) in enumerate(bands):
                key = 2**53 + 1 + i
                rows.append(
                    (
                        key,
                        17.0,
                        Gaia.ROW.pack(
                            key,
                            i,
                            0,
                            17.0,
                            g,
                            b,
                            r,
                            7 if i == 5 else 1,
                            1,
                            mask,
                        ),
                    )
                )
            plan = catalog.write_plan(
                root / "plan",
                [(0, 360, *catalog.receipt(root / "cache", rows))],
            )
            pin = catalog.invoke(BUILDER, "build", base, plan, 1, 5, 2)[
                0
            ].split()[0]
            args = (base, pin, cal, output, NATIVE, 7)
            grid = (cal / "response").read_bytes()
            for count, skip, stream in [
                (62, 0, grid[:-1]),
                (62, 0, grid + b"x"),
                (59025, 0, b""),
                (62, len(rows) + 1, grid),
            ]:
                result = subprocess.run(
                    [NATIVE, base, pin, str(count), str(skip)],
                    input=stream,
                    capture_output=True,
                )
                self.assertEqual(result.returncode, 1)
            original = photo._write

            def interrupt(path, data):
                if path.name == "7.fit":
                    raise InterruptedError
                original(path, data)

            with patch.object(photo, "_write", interrupt):
                with self.assertRaises(InterruptedError):
                    photo.prepare(*args)
            first = output / "0.fit"
            inode = first.stat().st_ino
            self.assertFalse((output / "manifest.json").exists())
            with self.assertRaises(OSError):
                photo.prepare(*args, verify="0" * 64)
            catalog.invoke(BUILDER, "open", base, pin)
            seal = photo.prepare(*args)
            self.assertEqual(first.stat().st_ino, inode)
            command = [
                *module,
                "--native",
                NATIVE,
                "--base",
                base,
                "--pin",
                pin,
                "--output",
                output,
                "--block",
                "7",
                "--verify",
                seal,
            ]
            self.assertEqual(
                subprocess.check_output(command, text=True).strip(), seal
            )
            other = root / "other"
            photo.prepare(base, pin, cal, other, NATIVE, 100)
            payload = b"".join(
                (output / f"{i}.fit").read_bytes()[64:]
                for i in range(0, len(rows), 7)
            )
            self.assertEqual(payload, (other / "0.fit").read_bytes()[64:])
            records = list(struct.iter_unpack("<fHBBHhI", payload))
            self.assertEqual({v[2] for v in records}, set(range(5)))
            self.assertEqual(
                [v[2] for v in records[:11]], [1, 0, 0, 2, 3, 4, 2, 2, 3, 4, 2]
            )
            self.assertEqual(
                [v[3] for v in records[:7]], [4, 128, 128, 17, 32, 104, 6]
            )
            self.assertEqual(records[7][5], 32767)
            x = 25.3313 - 24.7747
            expected = 2 - sum(
                c * x**i
                for i, c in enumerate(
                    [
                        1.23624948,
                        0.0271248296,
                        0.0498526892,
                        -0.000260736309,
                        -0.00128923966,
                    ]
                )
            )
            self.assertEqual(records[0][5], round(1000 * expected))
            red = 3.0001 - (
                0.9693039928500836
                + 6 * 0.27303299315310786
                - 36 * 0.015321080796383049
            )
            self.assertEqual(records[10][5], round(1000 * red))
            self.assertEqual(records[3][5], -32768)
            for (g, b, r, mask), row, record in zip(bands, rows, records):
                amp, s, status, flags, rms, cs, crc = record
                self.assertEqual(crc, zlib.crc32(row[2][:8]))
                if status not in (1, 2):
                    self.assertTrue(math.isnan(amp))
                    self.assertEqual((s, rms, cs), (65535, 65535, -32768))
                    continue
                if mask & 16:
                    g = 10 ** (0.4 * (25.623715 - 17))
                score, index, a = exhaustive(g, b, r)
                self.assertEqual(s, index)
                self.assertAlmostEqual(amp, a, delta=1e-6)
                self.assertEqual(rms, round(1e4 * math.sqrt(score / 3)))
            with self.assertRaises(Gaia.IntegrityError):
                photo.prepare(*args, verify="0" * 64)
            with self.assertRaises(ValueError):
                photo.prepare(*args[:-1], 0)
            for file in [
                cal / "response",
                cal / "calibration.json",
                first,
                output / "manifest.json",
                output / "plan.json",
                base / "manifest",
                base / "rows",
                base / "index",
            ]:
                data = file.read_bytes()
                if file.name == "rows":
                    bad = data[56:112] + data[:56] + data[112:]
                elif file.name == "plan.json":
                    bad = data.replace(b"GaiaDR4", b"GaiaDR3")
                else:
                    bad = data[:-1]
                file.write_bytes(bad)
                with self.assertRaises(Gaia.IntegrityError):
                    photo.prepare(*args, verify=seal)
                file.write_bytes(data)
            photo.bundle(root / "real")
            (root / "real" / "response").write_bytes(b"bad")
            with self.assertRaises(Gaia.IntegrityError):
                photo.calibration(root / "real")
            with self.assertRaises(Gaia.IntegrityError):
                photo.check_records(payload[:16], [rows[1][2][:8]], 62)
            with self.assertRaises(ValueError):
                photo.prepare(base, pin, cal, base, NATIVE)
            with self.assertRaises(Gaia.IntegrityError):
                photo.prepare(*args[:-1], 8)
            with self.assertRaises(Gaia.IntegrityError):
                photo.check_records(payload[:15], [rows[0][2][:8]], 62)
            with self.assertRaises(Gaia.IntegrityError):
                photo.prepare(base, "0" * 64, cal, output, NATIVE)
            bad = bytearray(payload[:16])
            bad[6] = 4
            with self.assertRaises(Gaia.IntegrityError):
                photo.check_records(bad, [rows[0][2][:8]], 62)
            missing = output / "7.fit"
            missing.rename(root / "held")
            with self.assertRaises(FileNotFoundError):
                photo.prepare(*args)
            (root / "held").rename(missing)
            self.assertEqual(photo.prepare(*args), seal)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
