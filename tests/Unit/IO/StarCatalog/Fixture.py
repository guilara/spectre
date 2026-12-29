# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent synthetic TAP service. No networking or child processes."""

import base64
import hashlib
import json
import re
import struct
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from spectre.IO.StarCatalog.Prepare import parse


def deny_external(event, args):
    if event.startswith(
        (
            "socket.",
            "subprocess.",
            "os.spawn",
            "os.exec",
            "os.system",
            "os.posix_spawn",
        )
    ):
        raise AssertionError(event)


sys.addaudithook(deny_external)

DOCUMENT = """Version: 1
Release: GaiaDR4
Field: {Frame: ICRS, CenterDeg: [0, 0], RadiusDeg: 2}
Depth: {GMaxExclusive: 19, Breaks: [18]}
Cache: cache
Output: output
"""
FIRST = 9007199254740993
ROWS = [
    (FIRST, 359.0, 0.0, 17.0, 0.0, -1.0, 2.0),
    (FIRST + 1, 2.0, 0.0, 17.5, 3.0, 4.0, 5.0),
    (FIRST + 2, 0.0, 1.0, 18.0, -2.0, 0.0, 7.0),
    (FIRST + 3, 0.0, 1.0, 19.0, 1.0, 1.0, 1.0),
]
HEADER = """<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE type="results"><INFO name="QUERY_STATUS" value="OK"/><TABLE>
<FIELD name="source_id" datatype="long"/>
<FIELD name="ra" datatype="double" unit="deg"/>
<FIELD name="dec" datatype="double" unit="deg"/>
<FIELD name="phot_g_mean_mag" datatype="float" unit="mag"/>
<FIELD name="phot_g_mean_flux" datatype="double" unit="'electron'.s**-1"/>
<FIELD name="phot_bp_mean_flux" datatype="double" unit="'electron'.s**-1"/>
<FIELD name="phot_rp_mean_flux" datatype="double" unit="'electron'.s**-1"/>
<FIELD name="g_photometry_origin" datatype="char" arraysize="*"/>
<FIELD name="colour_origin" datatype="char" arraysize="*"/>
<DATA><BINARY2><STREAM encoding="base64">"""
TAIL = "</STREAM></BINARY2></DATA></TABLE></RESOURCE></VOTABLE>"


def envelope(raw):
    return HEADER.encode() + base64.b64encode(raw) + TAIL.encode()


def wire(row):
    origin = b"vari_cepheid"
    return (
        struct.pack(">Hqddfddd", 0, *row)
        + (len(origin).to_bytes(4, "big") + origin) * 2
    )


def expected(row):
    return struct.pack("<qddfdddBBH", *row, 4, 2, 0)


class Archive:
    revision = "fixture-1"

    def __init__(self):
        self.calls = []
        self.events = {}
        self.jobs = {}
        self.threshold = 100
        self.reverse = True

    def request(self, action, query, job, limit):
        self.calls.append((action, query, job))
        if self.events.get(action):
            event = self.events[action].pop(0)
            if isinstance(event, Exception):
                raise event
            return event
        start = int(re.search("source_id >= ([0-9]+)", query)[1])
        end = re.search("source_id < ([0-9]+)", query)
        stop = int(end[1]) if end else 2**63
        upper = float(re.search("mag < ([^ ]+)", query)[1])
        lower = re.search("mag >= ([^ ]+)", query)
        low = float(lower[1]) if lower else None
        cone = list(
            map(
                float, re.search(r"CIRCLE\('ICRS',([^)]+)", query)[1].split(",")
            )
        )
        # Membership is tabulated independently for two cones.
        samples = {
            (0.0, 0.0, 2.0): ROWS,
            (10.0, 90.0, 2.0): [(2**63 - 1, 210.0, 89.0, 17.0, 0.0, 1.0, 2.0)],
        }
        rows = [
            r
            for r in samples[tuple(cone)]
            if start <= r[0] < stop
            and (low is None or low <= r[3])
            and r[3] < upper
        ]
        if action == "control":
            fields = ET.fromstring(envelope(b"")).findall(".//{*}FIELD")
            schema = dict(
                release="GaiaDR4",
                table="gaiadr4.gaia_source",
                frame="ICRS",
                epoch="J2017.5 TCB",
                family="base-v1",
                fields=[
                    [f.get("name"), f.get("datatype"), f.get("unit", "")]
                    for f in fields
                ],
                origins=[
                    [
                        "all_source_photometry",
                        "gaia_source_environment",
                        "crowded_field_source",
                        "vari_cepheid",
                        "vari_rrlyrae",
                        "vari_eclipsing_binary",
                        "all_source_astrometry",
                    ],
                    ["all_source_photometry", "vari_cepheid", "vari_rrlyrae"],
                ],
                layout="<qddfdddBBH",
            )

            return json.dumps(
                dict(
                    revision=self.revision,
                    shell=dict(
                        schema=schema,
                        cone=cone,
                        magnitudes=[low, upper],
                    ),
                    count=len(rows),
                    epochs=[2017.5, 2017.5] if rows else [None, None],
                    ids=[str(r[0]) for r in rows],
                    rows={
                        str(r[0]): hashlib.sha256(expected(r)).hexdigest()
                        for r in rows
                    },
                    sha256=hashlib.sha256(
                        b"".join(map(expected, rows))
                    ).hexdigest(),
                ),
                sort_keys=True,
                separators=(",", ":"),
            ).encode()
        if action == "submit":
            name = str(len(self.jobs))
            self.jobs[name] = query
            return name.encode()
        assert self.jobs[job] == query
        if action == "poll":
            return b"COMPLETED"
        assert action == "result"
        if len(rows) > self.threshold:
            return envelope(b"").replace(
                b"</RESOURCE>",
                b'<INFO name="QUERY_STATUS" value="OVERFLOW"/></RESOURCE>',
            )
        if self.reverse:
            rows.reverse()
        return envelope(b"".join(map(wire, rows)))


class Case(TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.file = self.root / "input.yaml"
        self.file.write_text(DOCUMENT)
        self.plan = parse(self.file)
        self.archive = Archive()
        self.now = 1000

    def acquire(self):
        from spectre.IO.StarCatalog import Acquisition as acq

        return acq.acquire(self.plan, self.archive, lambda: self.now)

    def snapshot(self):
        return {
            p: (p.read_bytes(), p.stat().st_mtime_ns)
            for p in self.root.rglob("*")
            if p.is_file()
        }
