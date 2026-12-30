# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline synchronous ESA controls and durable recovery."""

import base64
import json
import sqlite3
import struct
import unittest
from unittest.mock import MagicMock, patch

from Fixture import DOCUMENT, FIRST, ROWS, Case, envelope, wire

from spectre.IO.StarCatalog import Acquisition as A
from spectre.IO.StarCatalog import Esa as e
from spectre.IO.StarCatalog import Gaia as g
from spectre.IO.StarCatalog import Prepare as p

META = [
    ("source_id", "long", "", ""),
    ("ra", "double", "", "deg"),
    ("dec", "double", "", "deg"),
    ("phot_g_mean_mag", "float", "", "mag"),
    *(
        (f"phot_{band}_mean_flux", "double", "", "'electron'.s**-1")
        for band in ("g", "bp", "rp")
    ),
    ("g_photometry_origin", "char", "*", ""),
    ("colour_origin", "char", "*", ""),
    ("ref_epoch", "double", "", "yr"),
]
DOC = DOCUMENT + "Provider: ESA\nRABreaks: [2]\n"


def table(fields, data):
    tags = "".join(
        f'<FIELD name="{name}" datatype="{kind}"'
        + (' arraysize="*"' if kind == "char" else "")
        + "/>"
        for name, kind in fields
    )
    return (
        '<VOTABLE><RESOURCE type="results"><INFO name="JOBID" value="1"/><INFO'
        f' name="QUERY_STATUS" value="OK"/><TABLE>{tags}<DATA><BINARY2><STREAM'
        ' encoding="base64">'
        + base64.b64encode(data).decode()
        + "</STREAM></BINARY2></DATA></TABLE></RESOURCE></VOTABLE>"
    ).encode()


def metadata():
    raw = b"".join(
        b"\0" + b"".join(struct.pack(">I", len(v)) + v.encode() for v in row)
        for row in META
    )
    return table(
        [(k, "char") for k in ("column_name", "datatype", "arraysize", "unit")],
        raw,
    )


def counts(n, first, last):
    return table(
        zip(
            ("n", "ne", "emin", "emax", "imin", "imax"),
            ("long", "long", "double", "double", "long", "long"),
        ),
        struct.pack(
            ">Bqqddqq", 0 if n else 60, n, n, 2017.5, 2017.5, first, last
        ),
    )


class Service:
    def __init__(self):
        self.calls = []

    def request(self, query, seconds):
        self.calls.append(query)
        if "TAP_SCHEMA" in query:
            return metadata()
        low = 18 if "mag >= 18.0" in query else -100
        high = 19 if "mag < 19.0" in query else 18
        rows = [
            r
            for r in ROWS
            if low <= r[3] < high and ((r[1] < 2) == ("ra < 2.0" in query))
        ]
        if "COUNT" in query:
            return counts(
                len(rows),
                rows[0][0] if rows else 0,
                rows[-1][0] if rows else 0,
            )
        if "SELECT source_id FROM" in query:
            return table(
                [("source_id", "long")],
                b"".join(struct.pack(">Bq", 0, r[0]) for r in rows),
            )
        return envelope(b"".join(map(wire, rows)))


class TestEsa(Case):
    def setUp(self):
        super().setUp()
        self.file.write_text(DOC)
        self.plan = p.parse(self.file)
        self.service = Service()

    def run_live(self):
        return p.execute(
            self.plan,
            False,
            False,
            False,
            True,
            self.service,
            lambda: self.now,
            True,
        )

    def test_leaf_pause(self):
        self.file.write_text(DOC + "Limits: {ReturnedRows: 10000}\n")
        plan = p.parse(self.file)
        service = Service()
        caps = []

        class Bounded:
            def request(self, q, seconds, *, maxrec):
                caps.append(maxrec)
                return service.request(q, seconds)

        with self.assertRaisesRegex(A.Deferred, "Verified one"):
            e.acquire(plan, Bounded(), pause_after_leaf=True)
        self.assertFalse(plan.receipt.exists())
        prior = list(service.calls)
        state = json.loads((plan.cache / "journal.json").read_bytes())["state"]
        self.assertIsNone(state["active"])
        self.assertEqual([11, 2, 2, 2, 2, 2001, 513], caps)
        self.file.write_text(DOC + "Limits: {ReturnedRows: 9999}\n")
        with self.assertRaises(g.IntegrityError):
            e.acquire(p.parse(self.file), Bounded())
        result = e.acquire(plan, Bounded())
        self.assertEqual(e.verify(plan), result)
        self.assertEqual(result["count"], 3)
        self.assertFalse(set(prior).intersection(service.calls[len(prior) :]))
        self.assertEqual(len(service.calls), len(set(service.calls)))

    def test_row_reservation(self):
        self.file.write_text(DOC + "Limits: {ReturnedRows: 11}\n")
        plan = p.parse(self.file)
        service = MagicMock()
        service.request.return_value = metadata()
        with self.assertRaises(A.ResourceLimit):
            e.acquire(plan, service)
        self.assertEqual(service.request.call_count, 1)
        with self.assertRaises(ValueError):
            p.execute(plan, True, False, False, False, pause_after_leaf=True)

    def test_limited_transport(self):
        with patch.object(e.http.client, "HTTPSConnection") as cls:
            reply = cls.return_value.getresponse.return_value
            reply.status = 503
            reply.getheader.return_value = "20"
            reply.read.return_value = b"unavailable"
            self.file.write_text(DOC + "Limits: {ReturnedRows: 10000}\n")
            plan = p.parse(self.file)
            with self.assertRaises(A.Deferred):
                e.acquire(plan)
            self.assertIn(
                "MAXREC=11", cls.return_value.request.call_args.args[1]
            )
            self.assertEqual(
                (plan.cache / "rejection-1.bin").read_bytes(), b"unavailable"
            )

    def test_extend(self):
        deep = self.plan
        self.file.write_text(DOC.replace("19, Breaks: [18]", "18"))
        self.plan = p.parse(self.file)
        self.assertEqual(self.run_live()["rows"], 2)
        self.assertEqual(len(self.service.calls), 5)
        self.plan = deep
        result = self.run_live()
        self.assertEqual([x["count"] for x in result["units"]], [1, 2])
        self.assertEqual(len(self.service.calls), 9)
        self.assertEqual(self.run_live(), result)
        self.assertEqual(len(self.service.calls), 9)
        with self.assertRaises(ValueError):
            p.execute(self.plan, False, True, False, True, live=True)
        before = self.snapshot()
        self.assertEqual(p.execute(deep, False, False, True, False), result)
        self.assertEqual(before, self.snapshot())
        for f in [
            next(deep.cache.glob("*control")),
            next(deep.cache.glob("*.vot")),
            deep.receipt,
        ]:
            data = f.read_bytes()
            f.write_bytes(data + b"x")
            with self.assertRaises(g.IntegrityError):
                e.verify(deep)
            f.write_bytes(data)
        self.assertEqual(e.verify(deep)["count"], 3)

    def test_limits(self):
        for value in ["[0]", "[360]", "[1,1]", "[2,1]", "true"]:
            self.file.write_text(DOC.replace("[2]", value))
            with self.assertRaises(ValueError):
                p.parse(self.file)
        self.file.write_text(DOC.replace("[2]", str(list(range(1, 14)))))
        self.plan = p.parse(self.file)
        with self.assertRaises(A.ResourceLimit):
            self.run_live()
        self.assertFalse(self.service.calls)
        self.file.write_text(DOC)
        self.plan = p.parse(self.file)
        self.service = MagicMock()
        self.service.request.side_effect = [metadata(), counts(2001, 1, 2001)]
        with self.assertRaises(A.ResourceLimit):
            self.run_live()
        self.assertEqual(self.service.request.call_count, 2)

    def test_backoff(self):
        self.service = MagicMock()
        self.service.request.side_effect = [
            A.Failure(429, "9"),
            A.Failure(503),
        ]
        with self.assertRaises(A.Deferred):
            self.run_live()
        self.now += 8
        with self.assertRaises(A.Deferred):
            self.run_live()
        self.now += 2
        for _ in range(2):
            with self.assertRaises(g.IntegrityError):
                self.run_live()
        self.assertEqual(self.service.request.call_count, 2)
        state = json.loads((self.plan.cache / "journal.json").read_bytes())[
            "state"
        ]
        self.assertEqual(state["wire"], 2 * g.MAX_BODY)
        self.assertEqual(state["decoded"], state["wire"])
        self.assertFalse(self.plan.receipt.exists())

    def test_timeout(self):
        self.service = MagicMock()
        self.service.request.side_effect = TimeoutError()
        for _ in range(2):
            with self.assertRaises(g.IntegrityError):
                self.run_live()
        self.assertEqual(self.service.request.call_count, 1)
        with self.assertRaises(TimeoutError):
            e._alarm(0, None)

    def test_wire(self):
        # One MSB mask byte and signed int64 2**53+1.
        raw = bytes.fromhex("00 0020000000000001")

        def control(data):
            return table([("source_id", "long")], data)

        self.assertEqual(e._values("ids", control(raw), "q"), [FIRST])
        for bad in (
            control(raw * 2),
            control(raw[:-1]),
            control(b"\1" + raw[1:]),
            control(b"\x80" + raw[1:]),
            control(raw).replace(b"OK", b"OVERFLOW"),
            control(raw)[:-2],
        ):
            with self.assertRaises(g.IntegrityError):
                e._values("ids", bad, "q")
        self.assertEqual(
            e._values("count", counts(0, 0, 0), "q"),
            [0, 0, None, None, None, None],
        )
        with self.assertRaises(g.IntegrityError):
            e._values("count", counts(1, 2, 1), "q")
        with self.assertRaises(g.IntegrityError):
            e._values("schema", metadata().replace(b"char", b"long"), "q")
        shell = dict(self.plan.shells[0], stripe=[2.0, 360.0])
        with self.assertRaises(g.IntegrityError):
            g.decode(
                envelope(wire(ROWS[1]) + wire(ROWS[0])), shell, 0, g.END_ID
            )
        with self.assertRaises(g.IntegrityError):
            g.validate(
                g.ROW.pack(*ROWS[2][:3], 17.0, 1.0, 2.0, 3.0, 4, 2, 0),
                shell,
                0,
                g.END_ID,
            )

    def test_transport(self):
        with patch.object(e.http.client, "HTTPSConnection") as cls:
            conn = cls.return_value
            r = conn.getresponse.return_value
            r.status = 200
            r.getheader.side_effect = lambda k, default=None: {
                "Content-Length": "3"
            }.get(k, default)
            r.read.return_value = b"abc"
            self.assertEqual(e.Transport().request("SELECT 1", 2), b"abc")
            self.assertEqual(cls.call_args.args[0], "gea.esac.esa.int")
            self.assertTrue(
                conn.request.call_args.args[1].startswith(
                    "/tap-server/tap/sync?"
                )
            )
            r.read.assert_called_once_with(g.MAX_BODY)
            r.read.return_value = b"a"
            with self.assertRaises(g.IntegrityError):
                e.Transport().request("q", 2)
            for headers in (
                {"Content-Encoding": "gzip"},
                {"Content-Length": str(g.MAX_BODY)},
                {"Transfer-Encoding": "chunked", "Content-Length": "3"},
            ):
                r.getheader.side_effect = headers.get
                with self.assertRaises(g.IntegrityError):
                    e.Transport().request("q", 2)
            r.status = 302
            with self.assertRaises(A.Failure):
                e.Transport().request("q", 2)
            self.assertEqual(conn.close.call_count, 6)

    def test_partition(self):
        ids = list(range(0, 4000, 3)) + [2**63 - 1]
        leaves = list(e._leaves(ids))
        self.assertEqual(
            [i for a, b, part in leaves for i in part if a <= i < b], ids
        )
        self.assertTrue(all(len(p) <= 512 for a, b, p in leaves))
        self.assertEqual(
            [x[1] for x in leaves[:-1]], [x[0] for x in leaves[1:]]
        )
        with patch.dict(e._POLICY, chunk=1):
            shell = dict(self.plan.shells[0], stripe=[0.0, 360.0])
            data = b"".join(g.ROW.pack(*r, 4, 2, 0) for r in ROWS[:2])
            self.plan.cache.mkdir()
            self.plan.output.mkdir()
            unit = e._unit(
                self.plan,
                [
                    (
                        shell,
                        [FIRST, FIRST + 1],
                        [
                            (0, FIRST + 1, data[:56]),
                            (FIRST + 1, g.END_ID, data[56:]),
                        ],
                    )
                ],
                "esa-local-" + "a" * 64,
                True,
            )
            self.assertEqual(unit["count"], 2)
            self.assertTrue(list(self.plan.cache.glob("*.split")))

    def test_interruption(self):
        self.plan.cache.mkdir()
        (self.plan.cache / "writer.lock").touch()
        with A.lease(self.plan.cache), self.assertRaises(A.Deferred):
            self.run_live()
        self.assertFalse(self.service.calls)
        original = A._write

        def interrupt(path, data, *args):
            if path.suffix == ".rows":
                raise InterruptedError
            return original(path, data, *args)

        with (
            patch.object(A, "_write", interrupt),
            self.assertRaises(InterruptedError),
        ):
            self.run_live()
        self.assertFalse(self.plan.receipt.exists())
        with self.assertRaises(FileNotFoundError):
            e.verify(self.plan)
        n = len(self.service.calls)
        self.assertEqual(self.run_live()["rows"], 3)
        self.assertEqual(len(self.service.calls), n)
        first = next(self.plan.cache.glob("*.control"))
        first.rename(self.plan.cache / "moved")
        with self.assertRaises(g.IntegrityError):
            self.run_live()
        self.assertEqual(len(self.service.calls), n)

    def test_reservation(self):
        self.service = MagicMock()
        self.service.request.side_effect = KeyboardInterrupt
        with self.assertRaises(KeyboardInterrupt):
            self.run_live()
        with self.assertRaises(g.IntegrityError):
            self.run_live()
        self.assertEqual(self.service.request.call_count, 1)
        journal = self.plan.cache / "journal.json"
        self.assertEqual(
            json.loads(journal.read_bytes())["state"]["wire"], g.MAX_BODY
        )
        journal.rename(self.plan.cache / "lost")
        with self.assertRaises(g.IntegrityError):
            self.run_live()
        self.assertEqual(self.service.request.call_count, 1)

    def test_bad_delivery(self):
        for i, body in enumerate(
            [
                metadata()[:-6],
                metadata().replace(b"OK", b"ERROR"),
                metadata().replace(
                    b"</RESOURCE>",
                    b'<INFO name="QUERY_STATUS" value="ERROR"/></RESOURCE>',
                ),
                metadata().replace(b"JOBID", b"QUERY"),
                metadata().replace(b"<TABLE>", b'<TABLE nrows="9">'),
                metadata().replace(b"OK", b"OVERFLOW"),
                b"x" * g.MAX_BODY,
            ]
        ):
            self.file.write_text(DOC.replace("Cache: cache", f"Cache: bad{i}"))
            self.plan = p.parse(self.file)
            self.service = MagicMock()
            self.service.request.return_value = body
            for _ in range(2):
                with self.assertRaises(g.IntegrityError):
                    self.run_live()
            self.assertEqual(self.service.request.call_count, 1)
            self.assertFalse(self.plan.receipt.exists())

    def test_drift(self):
        for i, kind in enumerate(("id", "count", "data", "overflow")):
            self.file.write_text(
                DOC.replace("Cache: cache", f"Cache: drift{i}")
            )
            self.plan = p.parse(self.file)

            def answer(q, seconds):
                reply = Service().request(q, seconds)
                if kind == "id" and q.startswith("SELECT source_id FROM"):
                    return table(
                        [("source_id", "long")],
                        struct.pack(">Bq", 0, FIRST + 4),
                    )
                if kind == "count" and "COUNT" in q:
                    return counts(1, FIRST, FIRST).replace(b"OK", b"ERROR")
                if "SELECT source_id,ra" in q:
                    if kind == "data":
                        return envelope(b"")
                    if kind == "overflow":
                        return reply.replace(b"OK", b"OVERFLOW")
                return reply

            self.service = MagicMock()
            self.service.request.side_effect = answer
            with self.assertRaises(g.IntegrityError):
                self.run_live()
            self.assertFalse(self.plan.receipt.exists())

    def test_empty(self):
        self.service = MagicMock()
        self.service.request.side_effect = [metadata()] + [counts(0, 0, 0)] * 4
        self.assertEqual(self.run_live()["rows"], 0)
        self.assertEqual(self.service.request.call_count, 5)
        self.assertEqual(
            [unit["count"] for unit in e.verify(self.plan)["units"]], [0, 0]
        )
        self.assertTrue(
            all(f.stat().st_size == 0 for f in self.plan.cache.glob("*.rows"))
        )

    def test_deadlines(self):
        with (
            patch.object(e, "_BYTES", g.MAX_BODY - 1),
            self.assertRaises(A.ResourceLimit),
        ):
            self.run_live()
        self.now += 901
        with self.assertRaises(A.ResourceLimit):
            self.run_live()
        self.assertFalse(self.service.calls)

    def test_retry_success(self):
        current = self.service
        self.service = MagicMock()
        self.service.request.side_effect = A.Failure(503, "10")
        with self.assertRaises(A.Deferred):
            self.run_live()
        self.now += 11
        self.service = current
        self.assertEqual(self.run_live()["rows"], 3)
        state = json.loads((self.plan.cache / "journal.json").read_bytes())[
            "state"
        ]
        self.assertEqual(len(state["operations"]["attempts"]), 10)
        self.assertEqual(
            state["wire"],
            g.MAX_BODY
            + sum(f.stat().st_size for f in self.plan.cache.glob("*.vot")),
        )

    def test_admission(self):
        with (
            patch.object(e, "_REQUESTS", 8),
            self.assertRaises(A.ResourceLimit),
        ):
            self.run_live()
        self.assertEqual(len(self.service.calls), 5)
        self.file.write_text(DOC.replace("[18]", "[17]"))
        self.plan = p.parse(self.file)
        with self.assertRaises(g.IntegrityError):
            self.run_live()
        self.assertEqual(len(self.service.calls), 5)


RANK_DOC = (
    DOCUMENT.replace("GMaxExclusive: 19, Breaks: [18]", "BrightestExterior: 20")
    + "Provider: ESA\nPilot: {PageRows: 2, MaxRows: 6}\n"
)


class RankService:
    """Scripted pages independent of the implementation's cursor."""

    def __init__(self, pages):
        self.pages = iter(pages)
        self.calls = []

    def request(self, query, seconds):
        self.calls.append(query)
        if "TAP_SCHEMA" in query:
            return metadata()
        if "ref_epoch" in query:
            self.rows = next(self.pages)
            return (
                table(
                    [
                        ("source_id", "long"),
                        ("phot_g_mean_mag", "float"),
                        ("ref_epoch", "double"),
                    ],
                    b"".join(
                        struct.pack(">Bqfd", 0, r[0], r[3], 2017.5)
                        for r in self.rows
                    ),
                )
                .replace(b'datatype="float"', b'datatype="float" unit="mag"')
                .replace(b'datatype="double"', b'datatype="double" unit="yr"')
            )
        return envelope(b"".join(wire(r) for r in self.rows))


class TestExterior(Case):
    def setUp(self):
        super().setUp()
        self.file.write_text(RANK_DOC)
        self.plan = p.parse(self.file)

    def test_union(self):
        # Equatorial points so the independent spatial test is exact.
        def star(i, ra, mag):
            return (FIRST + i, ra, 0.0, mag, 1.0, 0.0, -1.0)

        regions = [
            [
                star(7, 3, 8),
                star(3, 4, 9),
                star(1, 5, 9),
                star(4, 6, 9),
                star(2, 2, -3),
                star(8, 7, None),
            ],
            [],
            [star(0, 350, 11), star(6, 359, -4)],
        ]
        ordered = sorted(
            (
                r
                for region in regions
                for r in region
                if 2 < r[1] < 358 and r[3] is not None
            ),
            key=lambda r: (r[3], r[0]),
        )
        # Exercise the generated cursor against a single union. SQLite
        # supplies ordering and comparison, not TAP spatial semantics.
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.execute(
            "CREATE TABLE stars(source_id INTEGER, ra, dec, phot_g_mean_mag"
            " REAL, g, bp, rp)"
        )
        for region in regions:
            db.executemany("INSERT INTO stars VALUES(?,?,?,?,?,?,?)", region)

        class UnionService(RankService):
            def request(self, query, seconds):
                if "TAP_SCHEMA" not in query:
                    limit = int(query.split()[2])
                    predicate = (
                        "0=CONTAINS(POINT('ICRS',ra,dec),"
                        "CIRCLE('ICRS',0.0,0.0,2.0))"
                    )
                    tail = query.split(" WHERE " + predicate)[1]
                    found = list(
                        db.execute(
                            "SELECT * FROM stars WHERE ra > 2 AND ra < 358"
                            + tail
                            + " LIMIT ?",
                            (limit,),
                        )
                    )
                    if "ref_epoch" in query:
                        self.pages = iter([found])
                    else:
                        self.rows = found
                return super().request(query, seconds)

        service = UnionService([])
        result = e.acquire(self.plan, service)
        self.assertFalse(result["complete"])
        self.assertEqual([page["count"] for page in result["units"]], [2, 2, 1])
        self.assertIn("0=CONTAINS", service.calls[1])
        self.assertIn(
            f"phot_g_mean_mag = 9 AND source_id > {FIRST+1}", service.calls[3]
        )
        self.assertTrue(
            all(
                q.endswith("ORDER BY phot_g_mean_mag ASC,source_id ASC")
                for q in service.calls[1:]
            )
        )
        rows = []
        for i in range(3):
            path = self.plan.cache / f"{e.identity(self.plan)}-{i}.bin"
            rows.extend(g.ROW.iter_unpack(path.read_bytes()))
        self.assertEqual([r[:7] for r in rows], ordered)
        self.assertEqual(e.verify(self.plan), result)
        path.write_bytes(b"x")
        with self.assertRaises(g.IntegrityError):
            e.verify(self.plan)

    def test_stop_and_identity(self):
        self.file.write_text(RANK_DOC.replace("MaxRows: 6", "MaxRows: 3"))
        plan = p.parse(self.file)
        rows = [(FIRST + i, 5.0, 0.0, 8.1, 1.0, 2.0, 3.0) for i in range(3)]
        service = RankService([rows[:2], rows[2:]])
        result = e.acquire(plan, service)
        self.assertEqual(result["count"], 3)
        self.assertEqual(len(service.calls), 5)
        self.assertIn("SELECT TOP 1 ", service.calls[-1])
        self.assertIn("8.1000003814697265625", service.calls[-1])
        with self.assertRaises(g.IntegrityError):
            e.acquire(self.plan, service)
        self.assertEqual(len(service.calls), 5)
        plan.receipt.write_bytes(b"corrupt")
        with self.assertRaises(g.IntegrityError):
            e.verify(plan)

    def test_cross_page_duplicate(self):
        rows = [
            (FIRST + i, 5.0, 0.0, float(i), 1.0, 2.0, 3.0) for i in range(2)
        ]
        service = RankService([rows, [(FIRST, 5.0, 0.0, 4.0, 1.0, 2.0, 3.0)]])
        with self.assertRaises(g.IntegrityError):
            e.acquire(self.plan, service)
        self.assertEqual(len(service.calls), 4)
        self.assertFalse(self.plan.receipt.exists())

    def test_empty(self):
        self.assertEqual(e.acquire(self.plan, RankService([[]]))["count"], 0)

    def test_rim(self):
        with self.assertRaises(g.IntegrityError):
            e.acquire(self.plan, RankService([[ROWS[1]]]))

    def test_duplicate(self):
        row = (FIRST, 5.0, 0.0, 1.0, 0.0, 0.0, 0.0)
        with self.assertRaises(g.IntegrityError):
            e.acquire(self.plan, RankService([[row, row]]))

    def test_bounds(self):
        with self.assertRaises(A.Unavailable):
            e.acquire(self.plan)
        self.assertFalse(self.plan.cache.exists())
        for doc in (
            RANK_DOC.replace("MaxRows: 6", "MaxRows: 7"),
            RANK_DOC.replace("Exterior: 20", "Exterior: true"),
            RANK_DOC + "RABreaks: []\n",
            RANK_DOC.replace("Provider: ESA", ""),
        ):
            self.file.write_text(doc)
            with self.assertRaises(ValueError):
                p.parse(self.file)


if __name__ == "__main__":
    unittest.main()
