# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent foreground decisions, native base and offline replay."""

import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import Test_Catalog as catalog

from spectre.IO.StarCatalog import Foreground as fg
from spectre.IO.StarCatalog import Gaia

VERIFY, BUILD = sys.argv[1:3]


def fixture(n):
    rows = np.zeros(n, fg.BASE)
    rows["id"] = np.arange(n, dtype="<i8") + 2**53 + 1
    rows["ra"], rows["dec"], rows["mag"] = 81.28, -69.78, 17.0
    a = np.zeros(n, fg.CORRECTED)
    a["id"] = rows["id"]
    a["params"] = 31
    a["ep"] = a["sx"] = a["sy"] = 0.125
    a["x"], a["y"] = 1.9, 0.36
    a["ruwe"] = 1.4
    a["bad"] = b"F"
    return rows, a


def native(root, rows, center=(81.28, -69.78)):
    group = [
        (
            int(key),
            17.0,
            Gaia.ROW.pack(
                int(key), *center, 17.0, 1.0, math.nan, math.nan, 1, 1, 96
            ),
        )
        for key in rows["id"]
    ]
    receipt = catalog.receipt(root / "cache", group, 1.0, center=center)
    plan = catalog.write_plan(root / "plan", [(0, 360, *receipt)])
    base = root / "base"
    pin = catalog.invoke(BUILD, "build", base, plan, 1, 2, 2)[0].split()[0]
    return base, pin


def supplement(root, pin, a):
    directory = root / "supplement"
    directory.mkdir()
    parts = []
    for i in range(0, len(a), 3):
        chunk = a[i : i + 3][::-1]
        data = chunk.tobytes()
        (directory / f"{len(parts)}.bin").write_bytes(data)
        parts.append([len(chunk), catalog.sha(data)])
    desc = fg.descriptor(pin, "archive-corrected", parts, fg.PROFILE)
    data = catalog.compact(desc)
    (directory / "manifest.json").write_bytes(data)
    return directory, catalog.sha(data)


class TestForeground(unittest.TestCase):
    def test_quality(self):
        rows, a = fixture(22)
        a["p"] = 2
        a["params"][:3] = [7, 27, 3]
        a["ruwe"][3] = np.nextafter(np.float32(1.4), np.float32(2))
        a["p"][4] = -1
        a["ep"][5] = 0
        a["rho"][6:9] = [1, -1, np.nan]
        a["null"][9:12] = [0x4000, 256, 128]
        a["bad"][12:14] = b"T"
        a["null"][13] = 32
        a["sy"][14] = 0
        a["p"][15] = np.inf
        a["ruwe"][16] = np.nan
        a["sx"][17] = -1
        a["x"][18] = np.nan
        a["null"][19] = 64
        a["ep"][20] = np.inf
        a["bad"][21] = b"1"
        np.testing.assert_array_equal(
            fg.evidence(rows, a)[0],
            [5, 2, 0, 0, 3, 2, 5, 5, 5, 2, 5, 0, 0, 7, 5, 2, 0, 5, 5, 0, 2, 0],
        )
        a["bad"][1] = b"!"
        with self.assertRaises(Gaia.IntegrityError):
            fg.evidence(rows, a)

    def test_boundaries(self):
        rows, a = fixture(3)
        p = 0.2 + 5 * math.hypot(0.125, 0.05)
        a["p"] = [math.nextafter(p, 0), p, math.nextafter(p, 2)]
        np.testing.assert_array_equal(fg.evidence(rows, a)[0], [3, 3, 7])
        distances = np.array(
            [math.nextafter(25, 0), 25, math.nextafter(25, 26)]
        )
        with patch.object(fg, "distance", return_value=distances):
            np.testing.assert_array_equal(
                fg.classify(rows, a, "HighContrast"), [3, 3, 15]
            )
        raw = np.zeros(3, fg.RAW)
        for key in a.dtype.names:
            raw[key] = a[key]
        raw["p"] = 1.0
        raw["bias"] = [0.5, 0.0, 0.0]
        raw["null"][2] = 16
        np.testing.assert_array_equal(fg.evidence(rows, raw)[0], [3, 7, 2])
        with self.assertRaises(Gaia.IntegrityError):
            fg.distance(np.array([[1.0, 2.0, 1.0, 1.0, 2.0]]), [0, 0], [0, 0])
        with self.assertRaises(Gaia.IntegrityError):
            fg.radius(261.28, 69.78)

    def test_axes(self):
        def axes(ra, dec):
            u, v = np.radians([ra, dec])
            return np.array(
                [
                    [-np.sin(u), np.cos(u), 0],
                    [-np.cos(u) * np.sin(v), -np.sin(u) * np.sin(v), np.cos(v)],
                ]
            )

        for angle in (81.28, 90.0, 359.99, -0.01):
            m = fg.project(angle, -65.0, 2.0, 3.0, 1.0, 2.0, 0.5)
            rotate = axes(81.28, -69.78) @ axes(angle, -65.0).T
            cov = rotate @ np.array([[1.0, 1.0], [1.0, 4.0]]) @ rotate.T
            vec = rotate @ [2.0, 3.0]
            np.testing.assert_allclose(
                m[0], [*vec, cov[0, 0], cov[1, 1], cov[0, 1]], atol=1.0e-14
            )
            expected = vec @ np.linalg.solve(cov + np.diag([0.1, 0.2]), vec)
            self.assertAlmostEqual(
                fg.distance(m, [0, 0], [0.1, 0.2])[0], expected
            )
        self.assertAlmostEqual(fg.radius(81.28, -66.78), 3.0)

    def test_reference(self):
        def independent(i):
            mask = 2**64 - 1
            z = (i + 0x9E3779B97F4A7C15) & mask
            for shift, k in [
                (30, 0xBF58476D1CE4E5B9),
                (27, 0x94D049BB133111EB),
            ]:
                z = ((z ^ (z >> shift)) * k) & mask
            return (z ^ (z >> 31)) % 5 == 0

        ids = np.arange(120, dtype="<i8") + 2**60
        np.testing.assert_array_equal(
            fg.reserved(ids), [independent(int(i)) for i in ids]
        )
        m = np.array([[1.0, v, 0.2, 0.1, 0.0] for v in [0, 1, 2]])
        ref = fg.statistics(m, m)
        self.assertEqual(ref["center"], [1.0, 1.0])
        self.assertEqual(ref["variance"], [0.01, 1.4826**2 - 0.1])
        self.assertTrue(ref["provisional"])
        with self.assertRaises(Gaia.IntegrityError):
            fg.statistics(m, m[:0])
        with self.assertRaises(Gaia.IntegrityError):
            fg.refit([fixture(10)])

    def test_eligibility(self):
        near = np.array([math.nextafter(3, 0), 3, math.nextafter(3, 4)])
        mags = np.array([math.nextafter(19, 0), 19, math.nextafter(19, 20)])
        np.testing.assert_array_equal(
            fg.eligible_reference(3, near, 18), [True, True, False]
        )
        np.testing.assert_array_equal(
            fg.eligible_reference(3, 2, mags), [True, False, False]
        )
        np.testing.assert_array_equal(
            fg.eligible_reference(np.arange(8), 2, 18), np.arange(8) == 3
        )

    def test_coverage(self):
        rows, a = fixture(3)
        a["null"][1] = 32768
        with self.assertRaises(Gaia.IntegrityError):
            fg.join(rows, a)
        a["null"] = 0
        a["id"][1] = a["id"][2]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base, pin = native(root, rows)
            sup, key = supplement(root, pin, a)
            dest = root / "mask"
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(
                    base, pin, VERIFY, "Conservative", "create", dest, sup, key
                )
            self.assertFalse((dest / "manifest.json").exists())
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(
                    base,
                    pin,
                    VERIFY,
                    "Conservative",
                    "validate",
                    directory=sup,
                    supplement_pin="wrong",
                )
            with self.assertRaises(ValueError):
                fg.prepare(base, pin, VERIFY, "Original", "create", base)
            with self.assertRaises(ValueError):
                fg.prepare(base, pin, VERIFY, "Original", "verify", dest)
            with self.assertRaises(ValueError):
                fg.prepare(base, pin, VERIFY, "Original", "validate", block=0)

    def test_foreign(self):
        rows, a = fixture(3)
        for records in (
            a[:2],
            np.append(a, a[:1]),
            a.astype(fg.CORRECTED, copy=True),
        ):
            if len(records) == 3:
                records["id"][0] = records["id"][1]
            with self.assertRaises(Gaia.IntegrityError):
                fg.join(rows, records)
        a["id"][-1] += 1
        with self.assertRaises(Gaia.IntegrityError):
            fg.join(rows, a)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base, pin = native(root, rows, (0.0, 0.0))
            sup, key = supplement(root, pin, a)
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(
                    base,
                    pin,
                    VERIFY,
                    "Conservative",
                    "validate",
                    directory=sup,
                    supplement_pin=key,
                )
            self.assertEqual(
                fg.prepare(base, pin, VERIFY, "Original", "validate")["kept"], 3
            )

    def test_product(self):
        rows, a = fixture(7)
        a["p"][[0, 4, 6]] = 2
        a["x"][[1, 5, 6]] = 40
        a["params"][2:6] = [0, 31, 7, 27]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base, pin = native(root, rows)
            sup, key = supplement(root, pin, a)
            dest = root / "C"
            args = dict(
                base=base,
                pin=pin,
                native=VERIFY,
                selection="HighContrast",
                output=dest,
                directory=sup,
                supplement_pin=key,
                block=2,
            )
            expected = bytes([7, 11, 0, 3, 5, 10, 15])
            info = fg.prepare(**args, action="validate")
            self.assertFalse(dest.exists())
            self.assertEqual(info["payload"], catalog.sha(expected))
            self.assertEqual(info["neither"], 1)
            self.assertEqual(info["kept"], 2)
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(**args, action="refit")
            original = fg._write

            def interrupt(path, data):
                if path.name == "2.mask":
                    raise InterruptedError
                original(path, data)

            with patch.object(fg, "_write", interrupt):
                with self.assertRaises(InterruptedError):
                    fg.prepare(**args, action="create")
            first = dest / "0.mask"
            inode = first.stat().st_ino
            self.assertFalse((dest / "manifest.json").exists())
            with self.assertRaises(FileNotFoundError):
                fg.prepare(**args, action="verify", verify=info["pin"])
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(**dict(args, block=1), action="create")
            self.assertEqual(fg.prepare(**args, action="create"), info)
            self.assertEqual(inode, first.stat().st_ino)
            result = subprocess.check_output(
                [
                    sys.executable,
                    "-m",
                    "spectre.IO.StarCatalog.Foreground",
                    "verify",
                    "HighContrast",
                    "--base",
                    base,
                    "--pin",
                    pin,
                    "--native",
                    VERIFY,
                    "--output",
                    dest,
                    "--block",
                    "2",
                    "--supplement",
                    sup,
                    "--supplement-pin",
                    key,
                    "--verify",
                    info["pin"],
                ]
            )
            self.assertEqual(json.loads(result), info)
            other = fg.prepare(
                **dict(args, output=root / "alt", block=5), action="create"
            )
            self.assertEqual(other["payload"], info["payload"])
            b = fg.prepare(
                **dict(args, output=root / "B", selection="Conservative"),
                action="create",
            )
            self.assertEqual(b["kept"], 4)
            self.assertEqual(
                b["payload"], catalog.sha(bytes(v & 7 for v in expected))
            )
            for v in expected:
                self.assertLessEqual(v & 12 == 0, v & 4 == 0)
            manifest = sup / "manifest.json"
            saved = manifest.read_bytes()
            for field, value in [
                ("base", "foreign"),
                ("profile", "wrong"),
                ("table", "gaiadr3.gaia_source"),
                ("correction", "raw"),
                ("correction", "double"),
                ("parts", []),
            ]:
                obj = json.loads(saved)
                obj[field] = value
                bad = catalog.compact(obj)
                manifest.write_bytes(bad)
                with self.assertRaises(Gaia.IntegrityError):
                    fg.prepare(
                        **dict(args, supplement_pin=catalog.sha(bad)),
                        action="validate",
                    )
            manifest.write_bytes(saved)
            for file in [first, dest / "manifest.json", sup / "2.bin"]:
                data = file.read_bytes()
                file.write_bytes(data[:-1])
                with self.assertRaises(Gaia.IntegrityError):
                    fg.prepare(**args, action="verify", verify=info["pin"])
                file.write_bytes(data)
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(**args, action="verify", verify="wrong")
            with self.assertRaises(Gaia.IntegrityError):
                fg.prepare(base, pin, VERIFY, "Conservative", "validate")
            self.assertEqual(
                fg.prepare(base, pin, VERIFY, "Original", "create", root / "A")[
                    "kept"
                ],
                7,
            )
            with self.assertRaises(subprocess.CalledProcessError):
                fg.prepare(base, "wrong", VERIFY, "Original", "validate")

    def test_empty(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows, a = fixture(0)
            base, pin = native(root, rows)
            sup, key = supplement(root, pin, a)
            info = fg.prepare(
                base,
                pin,
                VERIFY,
                "HighContrast",
                "create",
                root / "filtered",
                sup,
                key,
            )
            self.assertEqual(info["payload"], catalog.sha(b""))
            self.assertEqual(info["kept"], 0)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
