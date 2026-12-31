# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Anonymous UWS fixture. Persist the service separately across restarts."""

import base64
import json
import ssl
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from click.testing import CliRunner

from spectre.IO.StarCatalog import Acquisition as A
from spectre.IO.StarCatalog import Esa
from spectre.IO.StarCatalog import Survey as Q
from spectre.IO.StarCatalog import SurveyImport as I
from spectre.IO.StarCatalog import SurveyJobs as J
from spectre.IO.StarCatalog import SurveySource as S
from spectre.IO.StarCatalog.SurveyCli import survey

ID = 2**53 + 1
MODEL = b"fixture J2017.5 TCB"
CONFIG = dict(population="Exterior", target=3)
DEEP = dict(population="Original", limit=20.5)
ERROR = Q.IntegrityError


def vot(fields, raw):
    tags = ""
    for key, t, u in fields:
        size = ' arraysize="*"' if t == "char" else ""
        tags += f'<FIELD name="{key}" datatype="{t}" unit="{u}"{size}/>'
    return (
        '<VOTABLE><RESOURCE type="results">'
        '<INFO name="QUERY_STATUS" value="OK"/><TABLE>'
        + tags
        + '<DATA><BINARY2><STREAM encoding="base64">'
        + base64.b64encode(raw).decode()
        + "</STREAM></BINARY2></DATA></TABLE></RESOURCE></VOTABLE>"
    ).encode()


def strings(*values):
    return b"\0" + b"".join(
        struct.pack(">I", len(v)) + v.encode() for v in values
    )


def aggregate(ids):
    return vot(
        Esa._FIELDS["count"],
        struct.pack(
            ">Bqqddqq",
            0 if ids else 60,
            len(ids),
            len(ids),
            2017.5,
            2017.5,
            min(ids, default=0),
            max(ids, default=0),
        ),
    )


def responses(pop):
    deep = pop == "Original"
    table = [
        (k, "char", "") for k in ("schema_name", "table_name", "description")
    ]
    result = {
        Q.TABLE_QUERY: vot(
            table + [("size", "long", "")],
            strings("gaiadr4", Q.TABLE, "") + struct.pack(">q", 2000033276),
        ),
        Esa._SCHEMA: vot(
            Esa._FIELDS["schema"],
            b"".join(
                strings(k, t, "*" if t == "char" else "", u)
                for k, t, u in Esa._COLUMNS
            ),
        ),
    }

    def band(lo, hi, ids, mag):
        common = Q.root(pop) + Q.pred(lo, hi)
        count = "SELECT " + Esa._COUNT + common
        result[count] = aggregate(ids)
        scale = 1024 if lo is None else 8192
        hist = (
            f"SELECT t.mbin, COUNT(*) AS n FROM (SELECT FLOOR({scale} * "
            "g.phot_g_mean_mag) AS mbin"
            + common
            + ") AS t GROUP BY t.mbin"
        )
        result[hist] = vot(
            [("mbin", "double", ""), ("n", "long", "")],
            struct.pack(">Bdq", 0, mag * scale, len(ids)) if ids else b"",
        )
        if ids:
            result[
                "SELECT g.source_id, g.phot_g_mean_mag, g.ref_epoch" + common
            ] = vot(
                Q.GKEY,
                b"".join(struct.pack(">Bqfd", 0, i, mag, 2017.5) for i in ids),
            )
            result["SELECT " + Q.COLUMNS + common] = vot(
                Q.ROW_FIELDS,
                b"".join(
                    struct.pack(
                        ">HqddfdddII",
                        0x180,
                        i,
                        81.28,
                        -69.78 if deep else 0.0,
                        mag,
                        1.0,
                        1.0,
                        1.0,
                        0,
                        0,
                    )
                    for i in reversed(ids)
                ),
            )
            if not deep and lo:
                result[count + " AND g.phot_g_mean_mag < 10"] = aggregate([])
                result[count + " AND g.phot_g_mean_mag = 10"] = aggregate(ids)
                result[
                    count
                    + f" AND g.phot_g_mean_mag = 10 AND g.source_id <= {ID+1}"
                ] = aggregate(ids[:2])
        return hist

    band(None, 10.0, [ID + 10], 9.0)
    ids = [ID, ID + 1, ID + 2]
    cancel = band(10.0, 10.0625, ids, 10.0)
    band(10.0, 10.03125, ids, 10.0)
    if deep:
        band(10.03125, 10.0625, [], 0)
        for i in range(1, 168):
            band(10 + i / 16, 10 + (i + 1) / 16, [], 0)
    return result, cancel


class Clock:
    now = 1000000

    def time(self):
        return self.now

    def sleep(self, t):
        self.now += t


class Service:
    def __init__(self, path, config, mode=""):
        self.responses, self.cancel = responses(config["population"])
        self.path = path
        self.jobs = path.read_text().splitlines() if path.exists() else []
        self.mode = mode
        self.tried = 0

    def request(self, path, query, limit):
        if path == Q.CAPABILITIES:
            return (
                200,
                None,
                None,
                (
                    b"<caps>ADQL CONTAINS<outputLimit><hard>50000"
                    b"</hard></outputLimit></caps>"
                ),
            )
        if path == Q.MODEL:
            return 200, None, None, MODEL
        if query:
            assert path == J.ASYNC and query in self.responses, query
            if self.mode == "pressure":
                self.tried += 1
                if self.tried == 1:
                    raise J.NotSent
                if self.tried == 2:
                    return 429, None, "900", b""
                if self.tried == 3:
                    return 503, None, None, b"rejected"
            if self.mode == "deny":
                return 403, None, None, b""
            if self.mode == "unknown":
                raise TimeoutError
            self.jobs.append(query)
            with self.path.open("a") as f:
                print(query, file=f)
            if self.mode == "ambiguous":
                raise KeyboardInterrupt
            return 303, J.ASYNC + "/" + str(len(self.jobs)), None, b""
        job = J.ASYNC + "/" + str(len(self.jobs))
        q = self.jobs[-1]
        if path == job + "/phase":
            if self.mode == "identified":
                raise KeyboardInterrupt
            if self.mode == "gone":
                return 404, None, None, b""
            return (
                200,
                None,
                None,
                b"ABORTED" if q == self.cancel else b"COMPLETED",
            )
        if path == job and q == self.cancel:
            return (
                200,
                None,
                None,
                (
                    f"<job><jobId>{len(self.jobs)}</jobId>"
                    "<phase>ABORTED</phase>"
                    "<executionDuration>60</executionDuration>"
                    "<startTime>2026-01-01T00:00:00Z</startTime>"
                    "<endTime>2026-01-01T00:01:00Z</endTime>"
                    "<message>canceling statement"
                    f' {q.replace("<","&lt;")}</message></job>'
                ).encode(),
            )
        assert path == job + "/results/result", path
        data = self.responses[q]
        if self.mode == "drift" and q == Esa._SCHEMA:
            data = data.replace(b"unit=", b"broken=").replace(
                b"column_name", b"bad"
            )
        if self.mode == "broken":
            data = data[:-5]
        if self.mode == "overflow" and q.startswith("SELECT " + Q.COLUMNS):
            data = data.replace(
                b"</RESOURCE>",
                b'<INFO name="QUERY_STATUS" value="OVERFLOW"/></RESOURCE>',
            )
        return 200, None, None, data


def campaign(root, cfg, mode="", resume=False):
    service = Service(root.with_suffix(".jobs"), cfg, mode)
    clock = Clock()
    publish = J.publish

    def interrupt(path, data):
        if path.suffix == ".rows" and mode == "before":
            raise KeyboardInterrupt
        publish(path, data)
        if (
            path.suffix == ".vot"
            and mode == "wire"
            and path.stat().st_size > 150
        ):
            raise KeyboardInterrupt
        if path.suffix == ".rows" and mode == "after":
            raise KeyboardInterrupt
        if path.name == "candidate.json" and mode == "candidate":
            raise KeyboardInterrupt

    with patch.object(J, "publish", interrupt):
        pin = J.acquire(root, cfg, service, clock, resume)
    if mode == "pressure":
        assert clock.time() - Clock.now >= 4800
    return pin


class Tests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        context = patch.object(Q, "MODEL_SHA", Q.sha(MODEL))
        context.start()
        self.addCleanup(context.stop)

    def invoke(self, *args, ok=True):
        r = CliRunner().invoke(survey, list(map(str, args)))
        if ok and r.exception:
            raise r.exception
        self.assertEqual(r.exit_code == 0, ok)
        return r.output

    def test_restarts(self):
        counts = None
        for mode in ("identified", "wire", "before", "after", "candidate"):
            p = self.root / mode
            with self.assertRaises(KeyboardInterrupt):
                campaign(p, CONFIG, mode)
            subprocess.run([sys.executable, __file__, "resume", p], check=True)
            history = p.with_suffix(".jobs").read_text().splitlines()
            self.assertEqual(history.count(Q.TABLE_QUERY), 2)
            self.assertEqual(
                sum(q.startswith("SELECT " + Q.COLUMNS) for q in history), 2
            )
            if counts is None:
                counts = history
            self.assertEqual(counts, history)
            self.assertEqual(J.status(p)["verified"], 3)
            self.assertTrue((p / "manifest.json").exists())

    def test_refusal(self):
        for mode in (
            "deny",
            "gone",
            "unknown",
            "ambiguous",
            "drift",
            "broken",
            "overflow",
        ):
            p = self.root / mode
            with self.assertRaises(
                (ERROR, KeyboardInterrupt, Q.G.Overflow, J.ET.ParseError)
            ):
                campaign(p, CONFIG, mode)
            before = J.status(p)["calls"]
            with self.assertRaises(ERROR):
                campaign(p, CONFIG, resume=True)
            self.assertEqual(before, J.status(p)["calls"])
            self.assertFalse((p / "manifest.json").exists())
        with A.lease(self.root):
            with self.assertRaises(A.Deferred):
                campaign(self.root, CONFIG, resume=True)
        with patch.object(
            J.http.client.HTTPSConnection,
            "connect",
            side_effect=ssl.SSLEOFError,
        ):
            with self.assertRaises(J.NotSent):
                J.Transport().request(J.ASYNC, "q", 512)
        with self.assertRaises(ERROR):
            J.job_path("https://invalid.example/1")
        config = self.root / "config"
        config.write_text(json.dumps(CONFIG))
        self.invoke("acquire", config, "--root", self.root / "x", ok=False)
        self.assertFalse((self.root / "x").exists())

    def test_pipelines(self):
        for config in (CONFIG, DEEP):
            p = self.root / config["population"]
            pin = campaign(p, config, "pressure")
            parent = p / "manifest.json"
            source = [parent, "--pin", pin]
            status = json.loads(self.invoke("status", p))
            self.assertTrue(status["sealed"])
            self.assertEqual(status["partitions"], 2)
            self.invoke("verify-source", *source, "--replay", "all")
            with self.assertRaises(ERROR):
                campaign(p, config, resume=True)
            self.invoke("verify-source", parent, "--pin", "0" * 64, ok=False)
            base = p.with_suffix(".base")
            cmd = [
                "import",
                *source,
                "--output",
                base,
                "--native-dir",
                BIN,
                "--chunk",
                1,
                "--fan",
                2,
                "--complete",
            ]
            seal = json.loads(self.invoke(*cmd))["pin"]
            self.invoke(*cmd, ok=False)
            self.invoke(*cmd, "--verify", seal)
            rows = np.fromfile(base / "rows", S.ROW)
            expected = (
                [ID, ID + 1] + ([ID + 2] if config == DEEP else []) + [ID + 10]
            )
            self.assertEqual(list(rows["source_id"]), expected)
            subprocess.run([BIN / "StarVerifyCatalog", base, seal], check=True)
            cal = p.with_suffix(".cal")
            photo = [
                sys.executable,
                "-m",
                "spectre.IO.StarCatalog.Photometry",
                cal,
            ]
            subprocess.run([*photo, "--init", "synthetic"], check=True)
            fit = [
                *photo,
                "--base",
                base,
                "--pin",
                seal,
                "--native",
                BIN / "StarFitCatalog",
                "--output",
                p.with_suffix(".fit"),
            ]
            result = subprocess.check_output(fit).strip()
            self.assertEqual(
                subprocess.check_output([*fit, "--verify", result]).strip(),
                result,
            )
            (base / "locations").write_bytes(b"x")
            self.invoke(*cmd, "--verify", seal, ok=False)
            for key in ("null_mask", "colour_origin"):
                bad = rows.copy()
                bad[key][0] = 1
                with self.assertRaises(ERROR):
                    S.validate_rows(
                        bad,
                        config["population"],
                        dict(limits=[None, 11], ids=[None, None]),
                    )
            sealed = parent.read_bytes()
            unit = next((p / "parts").glob("*.rows"))
            original = unit.read_bytes()
            for data in (original[:-1], bytes(len(original))):
                unit.write_bytes(data)
                self.invoke("verify-source", *source, ok=False)
            unit.write_bytes(original)
            m = S.envelope(sealed)
            m["parts"]["f" * 64] = next(iter(m["parts"].values()))
            parent.write_bytes(J.wrap(m))
            self.invoke(
                "verify-source",
                parent,
                "--pin",
                Q.sha(parent.read_bytes()),
                ok=False,
            )
            m = S.envelope(sealed)
            m["parts"].popitem()
            incomplete = J.wrap(m)
            parent.write_bytes(incomplete)
            self.invoke(
                "verify-source", parent, "--pin", Q.sha(incomplete), ok=False
            )

    def test_invalid(self):
        part = [dict(file="a", count=2)]
        selection = self.root / "selection"
        for lines in ("a,0,3", "a,0,1\na,0,1", "a,-1,1"):
            selection.write_text("file,start,stop\n" + lines + "\n")
            with self.assertRaises(ERROR):
                I.selection_plan(
                    part, selection, Q.sha(selection.read_bytes()), False
                )
        for i, packet in enumerate(
            [bytes(65), bytes(130), bytes(65) + bytes(8) + b"x" + bytes(56)]
        ):
            stage = self.root / str(i)
            stage.mkdir()
            (stage / "import.json").write_bytes(b"{}")
            failed = subprocess.run(
                [BIN / "StarImportCatalog", stage, "2", "1", "2", Q.sha(b"{}")],
                input=packet,
            )
            self.assertNotEqual(failed.returncode, 0)
            self.assertFalse((stage / "manifest").exists())
        store = self.root / "store"
        ids = np.array([ID, ID + 1], "<i8")
        rows = np.zeros(2, S.ROW)
        rows["source_id"] = ids[::-1]
        store.write_bytes(bytes(520) + struct.pack("<Q", 528) + rows.tobytes())
        flags = bytes([5, 0])
        mask = self.root / "mask"
        kd = Q.sha(store.read_bytes())
        header = f"G3C1a1 DR4 2 {kd} {Q.sha(ids)} d e {Q.sha(flags)}"
        mask.write_bytes(header.encode().ljust(512) + flags)
        self.assertRaises(
            ERROR, I.load_mask, mask, Q.sha(mask.read_bytes()), store, ids
        )


def cached_edges(parent, pin):
    """Exercise real response bodies behind a simulated, ephemeral UWS."""
    root, pop, parts, ids, _ = S.validate_source_manifest(parent, pin)
    assert pop == "Exterior"
    m = S.envelope(S.checked(parent, pin))
    cached = S.Cached(root, m)

    class Playback:
        posts = 0

        def request(self, path, query, limit):
            if query is not None:
                assert path == J.ASYNC
                self.body = cached(query)
                self.posts += 1
                self.job = J.ASYNC + "/" + str(self.posts)
                return 303, self.job, None, b""
            if path == self.job + "/phase":
                return 200, None, None, b"COMPLETED"
            assert path == self.job + "/results/result"
            return 200, None, None, self.body

    for r, band in [(parts[0], m["bands"][0]), (parts[-1], m["bands"][-1])]:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            for d in ["queries", "events", "parts", "wire"]:
                (path / d).mkdir()
            state = dict(
                start=Clock.now,
                until=0,
                failures=0,
                calls=0,
                bytes=0,
                jobs=0,
                wire={},
                job=None,
                intent=None,
                parts={},
                identity=m["identity"],
            )
            session = J.Session(path, state, Playback(), Clock())
            lo, hi, scale = band["lo"], band["hi"], band["scale"]
            common = Q.root(pop) + Q.pred(lo, hi)
            agg = Q.count(session.query, common)
            h = Q.histogram(session.query, common, lo, hi, scale)
            assert sum(h.values()) == agg[0]
            a, b, sub = next(
                group
                for group in Q.groups(h, scale, lo, hi)
                if list(group[:2]) == r["limits"]
            )
            key = Path(r["file"]).stem
            prefix = sum(
                x["count"]
                for x in parts
                if x["limits"][1] <= (a if a is not None else -100)
            )
            J.store_partition(
                session, key, pop, a, b, sub, scale, prefix, len(ids)
            )
            payload = S.checked(path / r["file"], r["sha256"])
            assert payload == S.checked(root / r["file"], r["sha256"])
            print(
                json.dumps(
                    dict(
                        count=r["count"],
                        total=r["total"],
                        prefix=prefix,
                        posts=state["jobs"],
                        digest=Q.sha(payload),
                        tie=r["tie"],
                    )
                )
            )


if __name__ == "__main__":
    if sys.argv[1] == "cached":
        cached_edges(Path(sys.argv[2]), sys.argv[3])
    elif sys.argv[1] == "resume":
        with patch.object(Q, "MODEL_SHA", Q.sha(MODEL)):
            campaign(Path(sys.argv[2]), CONFIG, resume=True)
    else:
        BIN = Path(sys.argv.pop(1)).resolve()
        unittest.main(verbosity=2)
