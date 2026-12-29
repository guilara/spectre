# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent BINARY2 frames and offline rank acquisition tests."""

import base64
import io
import math
import re
import socket
import struct
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from Fixture import DOCUMENT, FIRST, HEADER, wire
from Test_Esa import counts, metadata, table

from spectre.IO.StarCatalog import Acquisition as A
from spectre.IO.StarCatalog import Esa, Gaia, Pages, PageStream, Prepare

HEAD = (
    b'<VOTABLE><RESOURCE type="results">'
    b'<INFO name="QUERY_STATUS" value="OK"/><TABLE>'
)
TAIL = (
    b"</STREAM></BINARY2></DATA></TABLE>"
    b'<INFO name="QUERY_STATUS" value="OK"/></RESOURCE></VOTABLE>'
)
SCIENCE = (
    HEADER[HEADER.index("<FIELD") :]
    .replace("\n", "")
    .replace('datatype="long"', 'datatype="long" unit=""')
    .replace('datatype="char"', 'datatype="char" unit=""')
    .encode()
)
IDS = (
    b'<FIELD name="source_id" datatype="long" unit=""/>'
    b'<FIELD name="ra" datatype="double" unit="deg"/>'
    b'<DATA><BINARY2><STREAM encoding="base64">'
)


def frame(data, control=False, status=b"OK"):
    return (
        HEAD
        + (IDS if control else SCIENCE)
        + base64.encodebytes(data)
        + TAIL.replace(b"OK", status)
    )


def sample(n=12):
    return [
        (
            0 if i == 0 else 2**63 - 1 if i == n - 1 else FIRST + i,
            [359.0, -0.0, 1.0][i % 3],
            0.0,
            18.0 if i % 4 == 3 else 17.0,
            -0.0,
            -3.0,
            2.25,
        )
        for i in range(n)
    ]


def binary(row):
    if row[0]:
        return wire(row)
    return struct.pack(">HqddfdddII", 0x580, *row, 0, 0)


def golden(rows):
    return b"".join(
        (
            struct.pack("<qddfdddBBH", *r, 4, 2, 0)
            if r[0]
            else struct.pack("<qddfdddBBH", *r[:5], math.nan, r[6], 0, 0, 416)
        )
        for r in rows
    )


class Service:
    def __init__(self, rows, events=(), move=""):
        self.rows = rows
        self.events = list(events)
        self.move = move
        self.calls = []

    def request(self, query, seconds):
        self.calls.append(query)
        if "TAP_SCHEMA" in query:
            return metadata()
        rows = [r for r in self.rows if (r[3] < 18) == ("mag < 18.0" in query)]
        if "COUNT" in query:
            return counts(
                len(rows),
                rows[0][0] if rows else 0,
                rows[-1][0] if rows else 0,
            )
        if query.startswith("SELECT source_id FROM"):
            return table(
                [("source_id", "long")],
                b"".join(struct.pack(">Bq", 0, r[0]) for r in rows),
            )
        if not query.startswith("SELECT TOP"):
            return frame(b"".join(map(binary, rows)))
        m = re.search(r"source_id > (\d+)", query)
        if m:
            rows = [r for r in rows if r[0] > int(m[1])]
        rows = rows[: int(query.split()[2])]
        control = "source_id,ra FROM" in query
        if self.move == "both" or self.move == "science" and not control:
            rows = [(r[0], 1.0, *r[2:]) if not r[0] else r for r in rows]
        if control:
            return frame(
                b"".join(struct.pack(">Bqd", 0, *r[:2]) for r in rows), True
            )
        event = self.events.pop(0) if self.events else b"OK"
        if isinstance(event, Exception):
            raise event
        return frame(b"".join(map(binary, rows)), status=event)


def plan(folder, strict=False):
    folder.mkdir()
    path = folder / "plan.yaml"
    path.write_text(DOCUMENT + ("Provider: ESA\n" if strict else ""))
    return Prepare.parse(path)


class TestPageStream(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.plan = plan(self.root / "case")
        self.now = 0

    def run_case(self, service, top=3, capacity=4):
        return Pages.prepare(
            self.plan, service, lambda: self.now, top=top, capacity=capacity
        )

    def test_fragments(self):
        with self.assertRaises(AssertionError):
            socket.socket()
        rows = sample()[:3]
        body = frame(b"".join(map(binary, rows)))
        for chunk in [1, 2, 3, 7, 91, 4093]:
            self.assertEqual(
                PageStream.decode(
                    io.BytesIO(body), self.plan.shells[0], -1, 3, False, chunk
                ),
                golden(rows),
            )
            ids = frame(
                b"".join(struct.pack(">Bqd", 0, *r[:2]) for r in rows), True
            )
            self.assertEqual(
                PageStream.decode(io.BytesIO(ids), None, -1, 3, True, chunk),
                b"".join(struct.pack("<qd", *r[:2]) for r in rows),
            )
        raw = binary(rows[1])
        for bad in [
            body[:-1],
            body + b"x" * 150,
            body.replace(b"deg", b"rad"),
            frame(raw[:-1]),
            frame(raw + raw),
            frame(raw[:54] + struct.pack(">I", 129)),
            frame(raw.replace(b"vari_cepheid", b"x" * 12)),
            frame(b"\x80" + raw[1:]),
            frame(b"").replace(b"</STREAM>", b"@@@@</STREAM>"),
            frame(b"").replace(b"</STREAM>", b"AA==AAAA</STREAM>"),
            body + b"x" * Gaia.MAX_BODY,
        ]:
            with self.assertRaises(Gaia.IntegrityError):
                PageStream.decode(
                    io.BytesIO(bad),
                    self.plan.shells[0],
                    -1,
                    3,
                    False,
                    4 if len(bad) < 4096 else 8192,
                )
        with self.assertRaises(ValueError):
            PageStream.decode(None, None, -1, 3, True, 0)
        for data in [
            struct.pack(">Bqd", 1, 0, 0.0),
            struct.pack(">Bqd", 0, 0, math.nan),
            b"".join(struct.pack(">Bqd", 0, i, 0.0) for i in range(4096)),
        ]:
            with self.assertRaises(Gaia.IntegrityError):
                PageStream.decode(
                    io.BytesIO(frame(data, True)), None, -1, 4096, True
                )

    def test_budgets(self):
        for i, (n, top, capacity) in enumerate(
            [(2001, 500, 32768), (12, 1, 4), (12, 3, 3), (1025, 2000, 1)]
        ):
            self.plan = plan(self.root / str(i))
            service = Service(sample(n))
            if i == 3:
                with self.assertRaises(A.ResourceLimit):
                    Pages._edges([[(j, j / 10) for j in range(n)]], capacity)
                continue
            with self.assertRaises(A.ResourceLimit):
                self.run_case(service, top, capacity)
            self.assertLessEqual(len(service.calls), 24)
        with self.assertRaises(Gaia.IntegrityError):
            self.run_case(Esa.Transport())
        with patch.object(Esa, "_BYTES", Gaia.MAX_BODY):
            with self.assertRaises(A.ResourceLimit):
                self.run_case(Service(sample()))

    def test_cooldown(self):
        for code, delay in [(429, 9), (503, 5)]:
            self.plan = plan(self.root / str(code))
            self.now = 0
            service = Service(sample(), [A.Failure(code, str(delay))])
            with self.assertRaises(A.Deferred):
                self.run_case(service)
            n = len(service.calls)
            self.now = delay - 1
            with self.assertRaises(A.Deferred):
                self.run_case(service)
            self.assertEqual(len(service.calls), n)
            self.now = delay
            pin = self.run_case(service)
            self.assertEqual(Pages.verify(self.plan, pin)["count"], 12)
        for i, events in enumerate(
            [
                [A.Failure(503), A.Failure(429)],
                [OSError()],
                [b"ERROR"],
                [b"OVERFLOW"] * 2,
            ]
        ):
            self.plan = plan(self.root / f"failure{i}")
            self.now = 0
            service = Service(sample(), events)
            if i == 0:
                with self.assertRaises(A.Deferred):
                    self.run_case(service)
                self.now = 6
            with self.assertRaises(Gaia.IntegrityError):
                self.run_case(service)
            n = len(service.calls)
            with self.assertRaises(Gaia.IntegrityError):
                self.run_case(service)
            self.assertEqual(len(service.calls), n)
            self.assertFalse((self.plan.cache / "rank.json").exists())

    def test_recovery(self):
        for stage in [".page", "rank.json"]:
            self.plan = plan(self.root / stage)
            service = Service(sample())
            write = A._write

            def interrupt(path, data, *args):
                if path.name.endswith(stage):
                    raise InterruptedError
                write(path, data, *args)

            with (
                patch.object(A, "_write", interrupt),
                self.assertRaises(InterruptedError),
            ):
                self.run_case(service)
            pin = self.run_case(service)
            self.assertEqual(len(service.calls), 15)
            self.assertEqual(Pages.verify(self.plan, pin)["count"], 12)
            with self.assertRaises(Gaia.IntegrityError):
                self.run_case(service)
            self.assertEqual(len(service.calls), 15)
            with self.assertRaises(Gaia.IntegrityError):
                Pages.verify(self.plan, "bad")
            (self.plan.cache / "0.page").write_bytes(b"x")
            with self.assertRaises(Gaia.IntegrityError):
                Pages.verify(self.plan, pin)

    def test_incompatible(self):
        service = Service(sample())
        service.rows[3] = (0, *service.rows[3][1:])
        with self.assertRaises(Gaia.IntegrityError):
            self.run_case(service)
        self.assertFalse(any("source_id,ra,dec" in q for q in service.calls))
        self.plan = plan(self.root / "time")
        service = Service(sample(), [A.Failure(503)])
        with self.assertRaises(A.Deferred):
            self.run_case(service)
        self.now = 900
        with self.assertRaises(A.ResourceLimit):
            self.run_case(service)
        with self.assertRaises(Gaia.IntegrityError):
            self.run_case(service, top=4)
        self.plan = plan(self.root / "strict", True)
        with self.assertRaises(Gaia.IntegrityError):
            self.run_case(service)
        self.plan = plan(self.root / "pin")
        pin = self.run_case(Service(sample()))
        root = Pages.verify(self.plan, pin)
        root["scope"] = "esa-local-delivery"
        data = A.canonical(root)
        (self.plan.cache / "rank.json").write_bytes(data)
        with self.assertRaises(Gaia.IntegrityError):
            Pages.verify(self.plan, A.digest(data))

    def test_evidence(self):
        with self.assertRaises(Gaia.IntegrityError):
            self.run_case(Service(sample(), move="science"))
        self.plan = plan(self.root / "moved")
        pin = self.run_case(Service(sample(), move="both"), capacity=5)
        Pages.verify(self.plan, pin)
        self.assertFalse(
            (self.plan.cache / "9.page")
            .read_bytes()
            .startswith(golden(sample()[:1]))
        )
        self.plan = plan(self.root / "over")
        service = Service(sample(), [b"OVERFLOW"])
        pin = self.run_case(service, top=6)
        root = Pages.verify(self.plan, pin)
        self.assertEqual(sum(p[4] == "OVERFLOW" for p in root["pages"]), 1)


if __name__ == "__main__":
    unittest.main()
