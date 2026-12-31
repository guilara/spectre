# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Bounded anonymous ESA TAP/UWS campaigns. No network in the reader."""

import http.client
import os
import random
import re
import shutil
import ssl
import tempfile
import time
from datetime import datetime
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlsplit
from xml.etree import ElementTree as ET

from . import Acquisition as A
from . import Esa, Gaia
from . import Survey as Q
from .Survey import dump, need, sha
from .SurveySource import checked, envelope, validate_source_manifest

ASYNC = "/tap-server/tap/async"
MIB = 1 << 20
LIMITS = dict(jobs=2000, calls=30000, bytes=12 << 30, seconds=7 * 86400)


class NotSent(Exception):
    """No HTTP bytes were sent."""


class Cancelled(Exception):
    """A known aggregate job reached its terminal execution deadline."""


def job_path(location):
    url = urlsplit(urljoin("https://" + Esa._HOST + ASYNC, location))
    need(
        url.scheme == "https"
        and url.netloc == Esa._HOST
        and not url.query
        and not url.fragment
        and re.fullmatch(ASYNC + r"/[A-Za-z0-9_-]{1,150}", url.path),
        "invalid job location",
    )
    return url.path


class Transport:
    """Single request, no redirects, session cookies, uploads or credentials."""

    def request(self, path, query, limit):
        conn = http.client.HTTPSConnection(Esa._HOST, timeout=65)
        try:
            try:
                conn.connect()
            except ssl.SSLCertVerificationError:
                raise
            except (ssl.SSLEOFError, ConnectionError, TimeoutError) as e:
                raise NotSent from e
            headers = {"Accept-Encoding": "identity"}
            body = None
            if query is not None:
                body = urlencode(
                    dict(
                        REQUEST="doQuery",
                        LANG="ADQL",
                        FORMAT="votable",
                        MAXREC=50000,
                        QUERY=query,
                        PHASE="RUN",
                    )
                ).encode()
                headers["Content-Type"] = "application/x-www-form-urlencoded"
            conn.request("POST" if body else "GET", path, body, headers)
            r = conn.getresponse()
            location = r.getheader("Location")
            # Save the redirect identity before reading any body.
            if query and r.status in (303, 302, 201):
                return r.status, location, r.getheader("Retry-After"), b""
            need(
                r.getheader("Content-Encoding", "identity") == "identity",
                "content encoding",
            )
            data = r.read(limit)
            length = r.getheader("Content-Length")
            need(
                len(data) < limit
                and (length is None or int(length) == len(data)),
                "bad HTTP extent",
            )
            return r.status, location, r.getheader("Retry-After"), data
        finally:
            conn.close()


def publish(path, data):
    if path.exists():
        need(
            not path.is_symlink() and path.read_bytes() == data,
            "conflicting artifact",
        )
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    tmp = Path(f.name)
    try:
        checked(tmp, sha(data), len(data))
        os.link(tmp, path)
        A._sync(path.parent)
    finally:
        tmp.unlink()


def wrap(s):
    return dump(dict(state=s, sha256=sha(dump(s))))


def status(root):
    return envelope(A._read(root / "survey.json"))


class Session:
    def __init__(self, root, s, transport, clock):
        self.root = root
        self.s = s
        self.transport = transport
        self.clock = clock

    def save(self):
        A._write(self.root / "survey.json", wrap(self.s), True)

    def request(self, key, path, query=None, limit=MIB):
        s = self.s
        while True:
            now = self.clock.time()
            need(now >= s["start"], "clock regression")
            if s["until"] > now:
                if s["until"] >= s["start"] + LIMITS["seconds"]:
                    raise A.ResourceLimit("deadline")
                self.clock.sleep(s["until"] - now)
                continue
            if (
                now - s["start"] >= LIMITS["seconds"] - 180
                or s["calls"] >= LIMITS["calls"]
                or (query and s["jobs"] >= LIMITS["jobs"])
                or s["bytes"] + limit > LIMITS["bytes"]
                or shutil.disk_usage(self.root).free < 8 << 30
            ):
                raise A.ResourceLimit("campaign limits")
            need(not s["intent"], "unresolved intent")
            s["calls"] += 1
            s["jobs"] += int(query is not None)
            s["bytes"] += limit
            event = dict(
                path=path,
                key=key,
                post=query is not None,
                at=now,
                seq=s["calls"],
                reserve=limit,
            )
            s["intent"] = event
            self.save()
            try:
                code, location, retry, data = self.transport.request(
                    path, query, limit
                )
            except ssl.SSLCertVerificationError:
                raise
            except NotSent:
                code, location, retry, data = 0, None, None, b""
            except (OSError, http.client.HTTPException):
                if query:
                    raise Gaia.IntegrityError("unknown submission outcome")
                code, location, retry, data = -1, None, None, b""
            need(len(data) < limit, "response limit")
            if query and code in (200, 201, 302, 303):
                if code == 200:
                    ident = ET.fromstring(data).findtext("{*}jobId", "")
                    need(
                        re.fullmatch("[A-Za-z0-9_-]{1,150}", ident),
                        "job identity",
                    )
                    location = ASYNC + "/" + ident
                s["job"] = dict(
                    path=job_path(location),
                    key=key,
                    polls=0,
                    at=self.clock.time(),
                    phase="PENDING",
                )
                s["until"] = self.clock.time() + A.retry_delay(
                    retry, self.clock.time()
                )
                self.save()
            retry_time = self.clock.time() + A.retry_delay(
                retry, self.clock.time()
            )
            event.update(
                code=code,
                sha256=sha(data),
                size=len(data),
                job=s["job"],
                retry=retry,
            )
            publish(self.root / "events" / str(s["calls"]), dump(event))
            s["intent"] = None
            if code >= 0:
                s["bytes"] += len(data) - limit
            s["until"] = retry_time
            if (query and s["job"]) or (not query and code == 200):
                s["failures"] = 0
                return data
            retryable = code in (-1, 0, 429) or (
                code == 503 and (not query or b"rejected" in data.lower())
            )
            need(retryable, "ESA failure " + str(code))
            i = s["failures"]
            s["failures"] += 1
            s["until"] = max(
                retry_time,
                self.clock.time()
                + [300, 1200, 3600][min(i, 2)]
                + random.randint(1, 30),
            )
            self.save()
            if i >= 3:
                raise A.Deferred("persistent service failure")

    def document(self, path, version=None):
        key = sha(path.encode() if version is None else dump([version, path]))
        wire = self.root / "wire" / (key + ".vot")
        if key not in self.s["wire"]:
            body = self.request(key, path, limit=4 * MIB)
            publish(wire, body)
            self.s["wire"][key] = sha(body)
            self.save()
        return checked(wire, self.s["wire"][key])

    def query(self, q, version=None):
        key = sha(q.encode() if version is None else dump([version, q]))
        s = self.s
        query = self.root / "queries" / (key + ".adql")
        wire = self.root / "wire" / (key + ".vot")
        publish(query, q.encode())
        if key in s["wire"]:
            return checked(wire, s["wire"][key], 24 * MIB)
        # A crash can leave the atomically published response ahead of state.
        if wire.exists():
            job = s["job"]
            need(
                job and job["key"] == key and job["phase"] == "COMPLETED",
                "unexpected result",
            )
            event = A._json(A._read(self.root / "events" / str(s["calls"])))
            need(
                event["key"] == key
                and event["code"] == 200
                and event["path"] == job["path"] + "/results/result",
                "unconfirmed result",
            )
            body = checked(wire, event["sha256"], 24 * MIB)
            s["wire"][key] = sha(body)
            s["job"] = None
            self.save()
            return body
        if not s["job"]:
            self.request(key, ASYNC, q)
            self.save()
        job = s["job"]
        need(
            job["key"] == key and job_path(job["path"]) == job["path"],
            "outstanding job conflict",
        )
        path = job["path"]
        while job["phase"] not in ("COMPLETED", "ABORTED"):
            need(
                job["polls"] < 60 and self.clock.time() - job["at"] < 129600,
                "expired job",
            )
            s["until"] = max(
                s["until"], self.clock.time() + min(20, 3 + job["polls"] * 2)
            )
            job["polls"] += 1
            phase = self.request(key, path + "/phase").decode("ascii").strip()
            need(
                phase
                in (
                    "PENDING",
                    "HELD",
                    "QUEUED",
                    "EXECUTING",
                    "COMPLETED",
                    "ABORTED",
                ),
                "terminal phase",
            )
            job["phase"] = phase
            self.save()
        if job["phase"] == "ABORTED":
            info = self.request(key, path)
            publish(self.root / "events" / (key + ".xml"), info)
            detail = ET.fromstring(info)
            need(
                detail.findtext("{*}jobId") == path.split("/")[-1]
                and detail.findtext("{*}phase") == "ABORTED"
                and not detail.findall(".//{*}result")
                and q in detail.findtext(".//{*}message", "")
                and "canceling statement"
                in detail.findtext(".//{*}message", ""),
                "unresolved cancellation",
            )
            duration = int(detail.findtext("{*}executionDuration"))

            def stamp(field):
                return datetime.fromisoformat(
                    detail.findtext("{*}" + field).replace("Z", "+00:00")
                )

            need(
                duration > 0
                and (stamp("endTime") - stamp("startTime")).total_seconds()
                >= duration,
                "early cancellation",
            )
            raise Cancelled
        body = self.request(key, path + "/results/result", limit=24 * MIB)
        publish(wire, body)
        s["wire"][key] = sha(body)
        s["job"] = None
        self.save()
        return body


def plan(config):
    need(
        isinstance(config, dict)
        and config.get("population") in ("Original", "Exterior"),
        "unknown population",
    )
    pop = config["population"]
    if pop == "Original":
        need(
            set(config) == {"population", "limit"} and config["limit"] == 20.5,
            "expected deep limit",
        )
    else:
        need(
            set(config) == {"population", "target"}
            and type(config["target"]) is int
            and 0 < config["target"] <= 20000000,
            "expected exterior target",
        )
    return dict(
        schema=Gaia.SCHEMA,
        ownership=Q.root(pop),
        limits=LIMITS,
        cap=Q.CAP,
        **config,
    )


def acquire(root, config, transport, clock=time, resume=False):
    policy = plan(config)
    if not resume:
        root.mkdir(mode=0o700)
        A._sync(root.parent)
    need(
        root.is_dir() and root.absolute() == root.resolve(),
        "stationary campaign required",
    )
    root = root.resolve()
    need(not (root / "manifest.json").exists(), "sealed campaign")
    with A.lease(root):
        if resume:
            s = status(root)
            need(
                all(
                    (root / d).resolve() == root.resolve() / d
                    for d in [
                        "events",
                        "parts",
                        "wire",
                        "queries",
                        "survey.json",
                        "manifest.json",
                    ]
                ),
                "moved artifact",
            )
            need(s["identity"] == sha(dump(policy)), "policy drift")
            need(
                s["policy"] == policy
                and not (root / "manifest.json").exists()
                and not s.get("stop"),
                "closed, stopped or changed campaign",
            )
        else:
            for folder in ["wire", "queries", "parts", "events"]:
                (root / folder).mkdir()
            s = dict(
                start=clock.time(),
                policy=policy,
                identity=sha(dump(policy)),
                calls=0,
                jobs=0,
                bytes=0,
                until=0,
                failures=0,
                intent=None,
                job=None,
                wire={},
                parts={},
                splits=[],
                verified=0,
            )
        c = Session(root, s, transport, clock)
        try:
            if s["intent"]:
                it = s["intent"]
                need(
                    not it["post"]
                    or (s["job"] and it["key"] == s["job"]["key"]),
                    "ambiguous POST",
                )
                event = root / "events" / str(it["seq"])
                if event.exists():
                    result = A._json(A._read(event))
                    need(
                        result["key"] == it["key"]
                        and result["code"] in (200, 201, 302, 303),
                        "unresolved response",
                    )
                    s["until"] = max(
                        s["until"],
                        clock.time()
                        + A.retry_delay(result["retry"], clock.time()),
                    )
                publish(
                    root / "events" / (str(it["seq"]) + ".interrupted"),
                    dump(it),
                )
                s["intent"] = None
            c.save()
            return run(c)
        except (A.ResourceLimit, A.Deferred):
            c.save()
            raise
        except Exception as exc:
            s["stop"] = type(exc).__name__
            c.save()
            raise


def store_partition(c, key, pop, a, b, sub, scale, total, target):
    s = c.s
    root = c.root
    if key not in s["parts"]:
        rec, payload = Q.select_partition(
            c.query, pop, a, b, sub, scale, target - total if target else None
        )
        name = "parts/" + key + ".rows"
        rec.update(file=name, identity=s["identity"])
        publish(root / name, payload)
        checked(root / name, rec["sha256"])
        raw = dump(rec)
        publish(root / "parts" / (key + ".json"), raw)
        checked(root / "parts" / (key + ".json"), sha(raw))
        s["parts"][key] = sha(raw)
        s["verified"] = total + rec["count"]
        c.save()
    else:
        rec = A._json(
            checked(root / "parts" / (key + ".json"), s["parts"][key])
        )
        need(
            rec["file"] == "parts/" + key + ".rows"
            and rec["identity"] == s["identity"],
            "part identity",
        )
        checked(root / rec["file"], rec["sha256"])


def run(c):
    s = c.s
    root = c.root
    policy = s["policy"]
    pop = policy["population"]
    target = policy.get("target")
    Q.service_limits(c.document(Q.CAPABILITIES))
    Q.epoch_model(c.document(Q.MODEL, 0))
    Q.metadata(lambda q: c.query(q, 0))
    bands = []
    lo = None
    total = 0
    # Binary fractions compare exactly to the stored binary32 magnitudes.
    edges = [10 + i / 16 for i in range(169 if not target else 257)]
    edges = sorted(set(edges + s["splits"]))
    pos = 0
    while pos < len(edges):
        hi = edges[pos]
        scale = 1024 if lo is None else 8192
        common = Q.root(pop) + Q.pred(lo, hi)
        k = sha(("SELECT " + Esa._COUNT + common).encode())
        try:
            agg = Q.count(c.query, common)
            h = Q.histogram(c.query, common, lo, hi, scale)
        except Cancelled:
            need(lo is not None and hi - lo >= 1 / 128, "subdivision exhausted")
            mid = (hi + lo) / 2
            edges.insert(pos, mid)
            s["splits"].append(mid)
            s["job"] = None
            c.save()
            continue
        need(sum(h.values()) == agg[0], "count disagreement")
        bands.append(dict(lo=lo, hi=hi, n=agg[0], scale=scale, aggregate=k))
        for a, b, sub in Q.groups(h, scale, lo, hi):
            key = sha(dump([s["identity"], a, b, sub, scale]))
            count = sum(sub.values())
            store_partition(c, key, pop, a, b, sub, scale, total, target)
            total += count
            if target and total >= target:
                break
        need(
            Q.count(lambda q: c.query(q, "after"), common) == agg, "band drift"
        )
        if target and total >= target:
            break
        pos += 1
        lo = hi
    need(not target or total >= target, "insufficient coverage")
    Q.epoch_model(c.document(Q.MODEL, "final"))
    Q.metadata(lambda q: c.query(q, "final"))
    manifest = dict(
        format="GaiaSurvey1",
        population=pop,
        identity=s["identity"],
        policy=policy,
        bands=bands,
        wire=s["wire"],
        parts=s["parts"],
        rows=s["verified"],
    )
    raw = wrap(manifest)
    pin = sha(raw)
    publish(root / "candidate.json", raw)
    validate_source_manifest(root / "candidate.json", pin, replay="all")
    publish(root / "manifest.json", raw)
    checked(root / "manifest.json", pin)
    return pin
