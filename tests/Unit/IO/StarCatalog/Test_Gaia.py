# Distributed under the MIT License.
# See LICENSE.txt for details.

import math
import unittest
from unittest.mock import patch

from Fixture import FIRST, ROWS, Case, envelope, wire

from spectre.IO.StarCatalog import Gaia as g


class TestGaia(Case):
    def test_golden(self):
        # Independent hand-coded bytes. Mask BP and colour_origin, preserve
        # measured zero G and negative RP. ID 2**53 + 1, magnitude 17.
        raw = bytes.fromhex(
            "0480 0020000000000001 0000000000000000 0000000000000000 41880000"
            " 0000000000000000 4000000000000000 bff0000000000000 0000000c"
            " 766172695f63657068656964 00000000"
        )
        shell = self.plan.shells[0]
        data = g.decode(envelope(raw), shell, 0, g.END_ID)
        self.assertEqual(len(data), 56)
        row = g.ROW.unpack(data)
        self.assertEqual(row[:5], (FIRST, 0.0, 0.0, 17.0, 0.0))
        self.assertTrue(math.isnan(row[5]))
        self.assertEqual(row[6:], (-1.0, 4, 0, 288))
        self.assertEqual(
            g.validate(data, shell, FIRST, FIRST + 1), [str(FIRST)]
        )
        for bad in [
            raw[:-1],
            raw + b"\0",
            raw[:52] + b"\xff" * 4,
            raw.replace(b"vari", b"zzzz"),
            b"\x80" + raw[1:],
            raw * 2,
        ]:
            with self.assertRaises(g.IntegrityError):
                g.decode(envelope(bad), shell, 0, g.END_ID)

    def test_esa_header_and_mask(self):
        # ESA places job metadata before the initial status. Preserve
        # masked BP and colour, signed zero and the ID beyond 2**53.
        shell = dict(self.plan.shells[0], stripe=[0.0, 1.0])
        query = g.query(shell, 0, g.END_ID)
        self.assertTrue(
            query.endswith("ra >= 0.0 AND ra < 1.0 ORDER BY source_id")
        )
        raw = bytes.fromhex(
            "0480 0020000000000001 0000000000000000 0000000000000000 41880000"
            " 8000000000000000 4000000000000000 bff0000000000000 0000000c"
            " 766172695f63657068656964 00000000"
        )
        body = envelope(raw).replace(
            b'<INFO name="QUERY_STATUS"',
            b'<INFO name="JOBID" value="unit"/><INFO name="QUERY_STATUS"',
        )
        echo = query.replace("<", "&lt;").encode()
        body = body.replace(
            b"<TABLE>", b'<INFO name="QUERY" value="' + echo + b'"/><TABLE>'
        )
        body = body.replace(
            b"</RESOURCE>", b'<INFO name="QUERY_STATUS" value="OK"/></RESOURCE>'
        )
        row = g.ROW.unpack(g.decode(body, shell, 0, g.END_ID))
        self.assertEqual(row[0], FIRST)
        self.assertEqual(math.copysign(1, row[4]), -1)
        self.assertTrue(math.isnan(row[5]))
        self.assertEqual(row[6:], (-1.0, 4, 0, 288))
        for bad in [
            body.replace(b"ORDER BY", b"ORDER XX"),
            body.replace(b"JOBID", b"QUERY_STATUS"),
            body.replace(b"</TABLE>", b"</TABLE><TABLE/>"),
        ]:
            with self.assertRaises(g.IntegrityError):
                g.decode(bad, shell, 0, g.END_ID)

    def test_esa_datalink(self):
        shell = dict(self.plan.shells[0], stripe=[0.0, 360.0])
        body = envelope(wire(ROWS[0]))
        meta = (
            b'<RESOURCE type="meta" name="ancillary"'
            b' utype="adhoc:service"><PARAM name="standardID"'
            b' value="ivo://ivoa.net/std/DataLink#links-1.0"/><GROUP><PARAM'
            b' name="ID" ref="SOURCE_ID"/></GROUP></RESOURCE>'
        )

        def add(extra):
            return body.replace(b"</VOTABLE>", extra + b"</VOTABLE>")

        self.assertEqual(
            g.decode(add(meta), shell, 0, g.END_ID),
            g.decode(body, shell, 0, g.END_ID),
        )
        for bad in [
            meta.replace(b"meta", b"results"),
            meta.replace(b"DataLink", b"unknown"),
            meta.replace(b"<GROUP>", b"<TABLE/><GROUP>"),
            meta.replace(b"<GROUP>", b"<INFO/><GROUP>"),
            meta + meta,
        ]:
            with self.assertRaises(g.IntegrityError):
                g.decode(add(bad), shell, 0, g.END_ID)

    def test_protocol(self):
        body = envelope(wire(ROWS[0]))
        shell = self.plan.shells[0]
        for before, after in [
            (b"deg", b"rad"),
            (b"<TABLE>", b'<TABLE nrows="2">'),
            (b"long", b"double"),
            (b"OK", b"ERROR"),
            (b"OK", b"INVALID"),
            (b"base64", b"other"),
            (b"QUERY_STATUS", b"INFO"),
            (b"</STREAM>", b"! </STREAM>"),
            (
                b"</RESOURCE>",
                b'<INFO name="QUERY_STATUS" value="ERROR"/></RESOURCE>',
            ),
            (b"BINARY2", b"TABLEDATA"),
            (b"source_id", b"identifier"),
            (b"<VOTABLE", b"<!DOCTYPE x><VOTABLE"),
        ]:
            with (
                self.subTest(before=before),
                self.assertRaises(g.IntegrityError),
            ):
                g.decode(body.replace(before, after), shell, 0, g.END_ID)
        for bad in (body[:-5], b"x" * (g.MAX_BODY + 1)):
            with self.assertRaises(g.IntegrityError):
                g.decode(bad, shell, 0, g.END_ID)
        with patch.object(g, "MAXREC", 1), self.assertRaises(g.Overflow):
            g.decode(body, shell, 0, g.END_ID)

    def test_geometry_and_ranges(self):
        for x, y, center, d in [
            (359, 0, 1, 2),
            (182, 90, 0, 90),
            (183, -90, 2, 90),
            (180, 0, 0, 180),
        ]:
            self.assertAlmostEqual(g.separation(x, y, [center, 0, 1]), d)
        one, two = self.plan.shells
        self.assertIn(
            "source_id < 9007199254740994", g.query(one, 0, FIRST + 1)
        )
        q = g.query(two, FIRST, g.END_ID)
        self.assertIn("phot_g_mean_mag >= 18.0", q)
        self.assertIn("phot_g_mean_mag < 19.0", q)
        self.assertIn("FROM gaiadr4.gaia_source", q)
        self.assertNotIn(str(g.END_ID), q)
        for row in (ROWS[0], ROWS[1]):
            self.assertTrue(g.decode(envelope(wire(row)), one, 0, g.END_ID))
        for row in (
            ROWS[2],
            (FIRST, 2.1, 0.0, 17.0, 1.0, 1.0, 1.0),
            (FIRST, 0.0, 0.0, 17.0, math.inf, 1.0, 1.0),
        ):
            with self.assertRaises(g.IntegrityError):
                g.decode(envelope(wire(row)), one, 0, g.END_ID)
        for raw in (
            b"?",
            g.ROW.pack(*ROWS[0], 9, 2, 0),
            g.ROW.pack(*ROWS[0], 4, 2, 512),
        ):
            with self.assertRaises(g.IntegrityError):
                g.validate(raw, one, 0, g.END_ID)


if __name__ == "__main__":
    unittest.main()
