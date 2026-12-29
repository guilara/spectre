# Distributed under the MIT License.
# See LICENSE.txt for details.

import json
import socket
import subprocess
import unittest
from unittest.mock import patch

from Fixture import DOCUMENT, ROWS, Case, envelope, expected, wire

from spectre.IO.StarCatalog import Acquisition as a
from spectre.IO.StarCatalog.Prepare import parse


class TestAcquisition(Case):
    def journal(self):
        return json.loads((self.plan.cache / "journal.json").read_bytes())[
            "state"
        ]

    def test_guard(self):
        with self.assertRaises(AssertionError):
            socket.socket()
        with self.assertRaises(AssertionError):
            subprocess.run(["never-launch"])

    def test_success(self):
        self.archive.threshold = 1
        result = self.acquire()
        self.assertEqual(result["count"], 3)
        self.assertEqual([len(s["leaves"]) for s in result["shells"]], [2, 1])
        self.assertEqual(len(self.archive.jobs), 4)
        self.assertEqual(self.journal()["decoded"], self.journal()["wire"])
        self.assertGreater(self.journal()["wire"], 1000)
        self.archive.calls.clear()
        snapshot = self.snapshot()
        self.assertEqual(self.acquire(), result)
        self.assertEqual(a.verify(self.plan), result)
        self.assertEqual(self.snapshot(), snapshot)
        self.assertFalse(self.archive.calls)
        self.file.write_text(
            DOCUMENT.replace("19, Breaks: [18]", "21, Breaks: [18,19,20]")
        )
        self.plan = parse(self.file)
        deep = self.acquire()
        self.assertEqual(deep["shells"][:2], result["shells"])
        self.assertEqual(deep["count"], 4)
        self.assertEqual(len(self.archive.jobs), 5)
        self.assertEqual(len(deep["shells"][-1]["leaves"]), 1)
        self.archive.revision = "different"
        with self.assertRaises(a.IntegrityError):
            self.acquire()

    def test_order_and_family(self):
        first = self.acquire()
        leaf = first["shells"][0]["leaves"][0]["key"]
        self.assertEqual(
            (self.plan.cache / (leaf + ".rows")).read_bytes(),
            expected(ROWS[0]) + expected(ROWS[1]),
        )
        ids = [str(r[0]) for r in ROWS[:3]]
        records = [(i, b"null") for i in ids]
        for bad in (
            records[:-1],
            records + records,
            records + [(str(9), b"x")],
        ):
            with self.assertRaises(a.IntegrityError):
                a.family_receipt(first, "supplement", ids, bad)
        with self.assertRaises(a.IntegrityError):
            a.family_receipt(first, "supplement", ["1", "2", "3"], records)
        extra = a.family_receipt(first, "supplement", ids, records)
        self.assertEqual(extra["count"], 3)
        self.assertEqual(
            extra["base"], a.digest(a.canonical(a.verify(self.plan)))
        )
        self.file.write_text(
            DOCUMENT.replace("cache", "other-cache").replace(
                "output", "other-output"
            )
        )
        self.plan = parse(self.file)
        self.archive.reverse = False
        self.assertEqual(self.acquire(), first)

    def test_pole(self):
        first = self.acquire()
        self.file.write_text(DOCUMENT.replace("[0, 0]", "[10, 90]"))
        self.plan = parse(self.file)
        other = self.acquire()
        self.assertEqual(other["count"], 1)
        self.assertEqual(other["ids"], a.digest(b'["9223372036854775807"]'))
        self.assertNotEqual(first["shells"][0], other["shells"][0])
        self.assertEqual(len(self.archive.jobs), 3)

    def test_controls(self):
        controls = [
            self.archive.request(
                "control", a.Gaia.query(shell, 0, 2**63), None, 1 << 20
            )
            for shell in self.plan.shells
        ]
        for old, new in [
            (b"GaiaDR4", b"GaiaDR3"),
            (b"2017.5]", b"2018.5]"),
            (b"J2017.5", b"J2016.0"),
            (b"deg", b"rad"),
            (b'"count":2', b'"count":1'),
            (b'"count":2', b'"count":true'),
            (b'"9007199254740993"', b"9007199254740993"),
            (b"base-v1", b"base-v2"),
        ]:
            self.archive.events["control"] = [controls[0].replace(old, new)]
            with self.subTest(old=old), self.assertRaises(a.IntegrityError):
                self.acquire()
        self.archive.events["control"] = [
            controls[0],
            controls[1].replace(b"9007199254740995", b"9007199254740993"),
        ]
        with self.assertRaisesRegex(a.IntegrityError, "across shells"):
            self.acquire()
        self.assertFalse(self.plan.receipt.exists())

    def test_overflow(self):
        self.archive.threshold = 0
        with self.assertRaisesRegex(a.IntegrityError, "Unsplittable"):
            self.acquire()
        self.assertFalse(self.plan.receipt.exists())

    def test_phase(self):
        self.archive.events["submit"] = [
            a.Failure(429, "Thu, 01 Jan 1970 00:17:00 GMT")
        ]
        self.archive.events["poll"] = [b"ERROR"]
        for now in (1000, 1019):
            self.now = now
            with self.assertRaises(a.Deferred):
                self.acquire()
        self.assertEqual(len(self.archive.calls), 2)
        self.now = 1020
        for _ in range(2):
            with self.assertRaisesRegex(a.IntegrityError, "phase"):
                self.acquire()
        self.assertEqual(len(self.archive.jobs), 1)
        self.assertGreater(self.journal()["metadata"], 1 << 20)

    def test_escape(self):
        target = self.root / "elsewhere"
        target.mkdir()
        self.plan.cache.symlink_to(target)
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.assertFalse(list(target.iterdir()))

    def test_oversize(self):
        self.archive.events["control"] = [b"a" * ((1 << 20) + 1)]
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.assertEqual(self.journal()["decoded"], 1 << 20)

    def test_queue(self):
        self.archive.events = {
            "control": [a.Failure(429, "90")],
            "poll": [b"EXECUTING", TimeoutError(), a.Failure(503)],
        }
        with self.assertRaises(a.Deferred):
            self.acquire()
        self.assertEqual(self.journal()["wire"], 1 << 20)
        self.now += 89
        with self.assertRaises(a.Deferred):
            self.acquire()
        self.assertEqual(len(self.archive.calls), 1)
        self.now += 1
        for _ in range(3):
            with self.assertRaises(a.Deferred):
                self.acquire()
            self.now += 30
        self.assertEqual(self.acquire()["count"], 3)
        self.assertEqual(len(self.archive.jobs), 2)
        self.assertGreaterEqual(self.journal()["wire"], 3 << 20)
        self.assertEqual(
            a.retry_delay("Thu, 01 Jan 1970 00:10:00 GMT", 10), 590
        )
        with self.assertRaises(a.IntegrityError):
            a.retry_delay("?", 0)

    def test_ambiguous(self):
        self.archive.events["submit"] = [TimeoutError()]
        for _ in range(2):
            with self.assertRaisesRegex(a.Deferred, "Ambiguous"):
                self.acquire()
        self.assertEqual(len(self.archive.calls), 2)
        self.assertIsNotNone(self.journal()["active"])

    def test_expiry(self):
        self.archive.events["poll"] = [a.Failure(410)]
        with self.assertRaises(a.Deferred):
            self.acquire()
        self.now += 10
        self.assertEqual(self.acquire()["count"], 3)
        self.assertEqual(len(self.archive.jobs), 3)

    def test_exhaustion(self):
        self.archive.events["control"] = [a.Failure(503)] * 6
        for _ in range(6):
            with self.assertRaises(a.Deferred):
                self.acquire()
            self.now += 500
        self.assertEqual(len(self.archive.calls), 5)
        self.assertEqual(self.journal()["wire"], 5 << 20)

    def test_permanent(self):
        self.archive.events["control"] = [a.Failure(403)]
        for _ in range(2):
            with self.assertRaises(a.IntegrityError):
                self.acquire()
        self.assertEqual(len(self.archive.calls), 1)

    def test_resource_and_lock(self):
        for key in ("TransferGiB", "DiskGiB", "MemoryGiB", "MinFreeGiB"):
            old = self.plan.limits[key]
            self.plan.limits[key] = 1000000 if key == "MinFreeGiB" else 0.000001
            with self.assertRaises(a.ResourceLimit):
                self.acquire()
            self.plan.limits[key] = old
        with a.lease(self.plan.cache), self.assertRaises(a.Deferred):
            self.acquire()
        self.assertFalse(self.archive.calls)

    def test_crash(self):
        original = a._write
        events = [".rows", ".rows", ".json", ".json", "final", "final"]

        def crash(path, data, replace=False):
            if (
                not replace
                and events
                and events[0]
                == ("final" if path.parent == self.plan.output else path.suffix)
            ):
                if len(events) in (5, 3, 1):
                    original(path, data)
                events.pop(0)
                raise InterruptedError
            original(path, data, replace)

        with patch.object(a, "_write", crash):
            for _ in range(6):
                with self.assertRaises(InterruptedError):
                    self.acquire()
        self.assertEqual(sum(c[0] == "result" for c in self.archive.calls), 3)
        self.archive.calls.clear()
        self.assertEqual(self.acquire()["count"], 3)
        self.assertFalse(self.archive.calls)
        self.assertEqual(len(self.archive.jobs), 2)

    def test_corruption(self):
        self.acquire()
        self.archive.calls.clear()
        for path in (
            list(self.plan.cache.glob("*.rows"))
            + [
                p
                for p in self.plan.cache.glob("*.json")
                if p.name != "journal.json"
            ]
            + list(self.plan.cache.glob("*.control"))
            + [self.plan.receipt]
        ):
            old = path.read_bytes()
            path.write_bytes(old[:-1])
            with self.assertRaises(a.IntegrityError):
                self.acquire()
            path.write_bytes(old)
        path = next(self.plan.cache.glob("*.rows"))
        path.unlink()
        path.symlink_to(self.file)
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.assertFalse(self.archive.calls)

    def test_conflicts(self):
        path = self.root / "x.rows"
        a._write(path, b"a")
        with self.assertRaises(a.IntegrityError):
            a._write(path, b"b")
        self.assertEqual(path.read_bytes(), b"a")
        with self.assertRaises(a.IntegrityError):
            a._path(self.root, "../escape.json")
        self.archive.events["result"] = [envelope(wire(ROWS[0]))]
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.assertFalse(self.plan.receipt.exists())
        self.assertFalse(list(self.plan.cache.glob("*.rows")))
        (self.plan.cache / "journal.json").write_bytes(b"{}")
        with self.assertRaises(a.IntegrityError):
            self.acquire()

    def test_drift(self):
        self.archive.events["control"] = [b'{"revision":"bad"}']
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.archive.events["result"] = [
            envelope(wire(ROWS[0]) + wire((*ROWS[1][:-1], 42.0)))
        ]
        with self.assertRaises(a.IntegrityError):
            self.acquire()
        self.assertFalse(list(self.plan.cache.glob("*.rows")))


if __name__ == "__main__":
    unittest.main()
