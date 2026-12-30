# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Small synchronous ESA acquisitions with independent ID controls."""

import http.client
import math
import signal
import ssl
import struct
import time
import xml.etree.ElementTree as ET
from dataclasses import replace
from decimal import Decimal
from urllib.parse import urlencode

from . import Acquisition as A
from . import Gaia as G
from . import PageStream
from .Acquisition import canonical, digest
from .Gaia import IntegrityError

_HOST = "gea.esac.esa.int"
_PATH = "/tap-server/tap/sync"
_POLICY = dict(
    version="esa-sync-1",
    endpoint="https://" + _HOST + _PATH,
    format="votable",
    maxrec=G.MAXREC,
    chunk=512,
    evidence="aggregate-ordered-ids-local-row-hashes",
    ownership="inclusive cone, half-open G, RA and ID",
)
_MAX_ROWS = 2000
_REQUESTS = 24
_BYTES = 16 << 20
_SECONDS = 900
_COLUMNS = [*G.SCHEMA["fields"], ["ref_epoch", "double", "yr"]]
_SCHEMA = (
    "SELECT column_name,datatype,arraysize,unit FROM TAP_SCHEMA.columns WHERE"
    " table_name='gaiadr4.gaia_source' AND column_name IN ("
    + ",".join("'" + f[0] + "'" for f in _COLUMNS)
    + ")"
)
_COUNT = (
    "COUNT(*) AS n,COUNT(ref_epoch) AS ne,MIN(ref_epoch) AS emin,MAX(ref_epoch)"
    " AS emax,MIN(source_id) AS imin,MAX(source_id) AS imax"
)
_FIELDS = {
    "schema": [
        (name, "char", "")
        for name in ("column_name", "datatype", "arraysize", "unit")
    ],
    "count": [
        ("n", "long", ""),
        ("ne", "long", ""),
        ("emin", "double", ""),
        ("emax", "double", ""),
        ("imin", "long", ""),
        ("imax", "long", ""),
    ],
    "ids": [("source_id", "long", "")],
}


_ORDER = "phot_g_mean_mag ASC,source_id ASC"


def _rank_policy(shell):
    x, y, radius = shell["cone"]
    return dict(
        version="exterior-rehearsal-1",
        endpoint=_POLICY["endpoint"],
        predicate=(
            "0=CONTAINS(POINT('ICRS',ra,dec),"
            f"CIRCLE('ICRS',{x},{y},{radius}))"
            " AND phot_g_mean_mag IS NOT NULL"
        ),
        order=_ORDER,
        magnitude="finite catalogue binary32, no flux substitution",
        schema=shell["schema"],
        target=shell["exterior"],
        pilot=shell["pilot"],
        live=False,
    )


def _rank_query(policy, top, cursor, control=False):
    fields = [field[0] for field in G.SCHEMA["fields"]]
    if control:
        fields = ["source_id", "phot_g_mean_mag", "ref_epoch"]
    where = policy["predicate"]
    if cursor is not None:
        # Exact decimal expansion of the original binary32 value.
        mag = format(Decimal.from_float(float.fromhex(cursor[0])), "f")
        where += (
            f" AND (phot_g_mean_mag > {mag} OR "
            f"(phot_g_mean_mag = {mag} AND source_id > {cursor[1]}))"
        )
    return (
        f"SELECT TOP {top} {','.join(fields)} FROM {G.SCHEMA['table']}"
        f" WHERE {where} ORDER BY {_ORDER}"
    )


def identity(plan):
    if "exterior" in plan.shells[0]:
        return digest(canonical(_rank_policy(plan.shells[0])))
    return digest(canonical([_POLICY, plan.shells, plan.stripes]))


def describe(plan):
    if "exterior" in plan.shells[0]:
        policy = _rank_policy(plan.shells[0])
        page = policy["pilot"]
        top = (
            min(page["PageRows"], page["MaxRows"])
            if page
            else min(1000, policy["target"])
        )
        return dict(
            **policy,
            metadata=_SCHEMA,
            candidate_first_query=_rank_query(policy, top, None),
            scope="Unqualified template only. No live exterior requests.",
        )
    return dict(
        **_POLICY,
        key=identity(plan),
        stripes=plan.stripes,
        requests=_REQUESTS,
        max_rows=_MAX_ROWS,
        metadata=_SCHEMA,
        minimum_requests=1 + len(plan.shells) * len(plan.stripes),
        root_queries=(
            [
                G.query(dict(shell, stripe=list(stripe)), 0, G.END_ID)
                for stripe in plan.stripes
                for shell in plan.shells
            ]
            if len(plan.stripes) * len(plan.shells) < _REQUESTS
            else []
        ),
        count_projection=_COUNT,
        id_projection="source_id",
    )


def _alarm(signum, frame):
    raise TimeoutError("ESA request deadline")


class Transport:
    """One direct GET, without proxies, authentication or redirects."""

    def request(self, query, seconds, *, maxrec=G.MAXREC):
        args = urlencode(
            dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="votable",
                MAXREC=maxrec,
                QUERY=query,
            )
        )
        if signal.getitimer(signal.ITIMER_REAL)[0]:
            raise A.Unavailable("Cannot replace an active deadline")
        old = signal.signal(signal.SIGALRM, _alarm)
        signal.setitimer(signal.ITIMER_REAL, seconds)
        try:
            connection = http.client.HTTPSConnection(
                _HOST, timeout=seconds, context=ssl.create_default_context()
            )
            try:
                connection.request(
                    "GET",
                    _PATH + "?" + args,
                    headers={"Accept-Encoding": "identity"},
                )
                reply = connection.getresponse()
                if reply.status != 200:
                    error = A.Failure(
                        reply.status, reply.getheader("Retry-After")
                    )
                    if maxrec != G.MAXREC:
                        error.body = reply.read(G.MAX_BODY)
                    raise error
                length = reply.getheader("Content-Length")
                encoding = reply.getheader("Transfer-Encoding")
                if (
                    reply.getheader("Content-Encoding", "identity")
                    != "identity"
                    or encoding not in (None, "chunked")
                    or (
                        length is not None
                        and (
                            encoding
                            or not length.isdecimal()
                            or int(length) >= G.MAX_BODY
                        )
                    )
                ):
                    raise IntegrityError("Unsupported encoding or size")
                body = reply.read(G.MAX_BODY)
                if len(body) >= G.MAX_BODY or (
                    length is not None and len(body) != int(length)
                ):
                    raise IntegrityError("Truncated or oversized response")
                return body
            finally:
                connection.close()
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, old)


def _values(kind, body, query):
    """Decode scalar aggregate, ID and metadata BINARY2 tables."""
    fields = _FIELDS[kind]
    try:
        declared, raw = G._stream(body, fields, query)
        result = []
        pos = 0
        while pos < len(raw):
            mask = raw[pos]
            pos += 1
            if mask & ((1 << (8 - len(fields))) - 1):
                raise IntegrityError("Control mask padding")
            row = []
            for index, (_, datatype, _) in enumerate(fields):
                if datatype == "char":
                    size = struct.unpack_from(">I", raw, pos)[0]
                    pos += 4
                    if size > 128 or pos + size > len(raw):
                        raise IntegrityError("Invalid metadata width")
                    value = raw[pos : pos + size].decode("ascii")
                    pos += size
                else:
                    value = struct.unpack_from(
                        ">q" if datatype == "long" else ">d", raw, pos
                    )[0]
                    pos += 8
                row.append(None if mask & (128 >> index) else value)
            result.append(row)
            if len(result) >= G.MAXREC:
                raise IntegrityError("Control hit MAXREC")
    except (
        G.Overflow,
        ET.ParseError,
        struct.error,
        ValueError,
        LookupError,
    ) as error:
        raise IntegrityError("Invalid TAP control") from error
    if declared is not None and declared != str(len(result)):
        raise IntegrityError("Wrong control length")
    if kind == "schema":
        expected = [
            [name, t, "*" if t == "char" else "", unit]
            for name, t, unit in _COLUMNS
        ]
        if sorted([[v or "" for v in row] for row in result]) != sorted(
            expected
        ):
            raise IntegrityError("DR4 schema changed")
    elif kind == "count":
        if len(result) != 1:
            raise IntegrityError("Missing aggregate")
        n, ne, lo, hi, first, last = result[0]
        if (
            n is None
            or n < 0
            or n != ne
            or (not n and result[0][2:] != [None] * 4)
            or (
                n
                and (
                    lo != 2017.5
                    or hi != lo
                    or first is None
                    or last is None
                    or not 0 <= first <= last
                )
            )
        ):
            raise IntegrityError("Wrong epoch or ID range")
        return result[0]
    else:
        ids = [r[0] for r in result]
        if any(i is None or i < 0 for i in ids) or ids != sorted(set(ids)):
            raise IntegrityError("Invalid ordered IDs")
        return ids
    return result


class _IncompatiblePlan(IntegrityError):
    """Reject a mismatched caller without blocking the original campaign."""


class _Session:
    """The durable journal reserves a full envelope until successful EOF."""

    def __init__(self, plan, journal, pause_after_leaf=False):
        self.pause_after_leaf = pause_after_leaf
        self.new_leaf = False
        self.plan = plan
        self.journal = journal
        self.evidence = []
        if journal:
            state = journal.state
            ops = state["operations"]
            family = digest(
                canonical([_POLICY, plan.shells[0]["cone"], plan.stripes])
            )
            if "exterior" in plan.shells[0]:
                family = identity(plan)
            if "ReturnedRows" in plan.limits:
                family = digest(
                    canonical([family, plan.limits["ReturnedRows"]])
                )
            if not ops:
                if A._path(plan.cache, "esa.started").exists():
                    raise IntegrityError("Missing ESA accounting")
                ops.update(
                    family=family,
                    shells=plan.shells,
                    start=journal.clock(),
                    attempts=[],
                    responses={},
                    ready=0,
                    blocked=None,
                )
                journal.save()
                A._write(A._path(plan.cache, "esa.started"), canonical(family))
            if ops.get("family") != family or A._read(
                A._path(plan.cache, "esa.started")
            ) != canonical(family):
                raise _IncompatiblePlan("Incompatible ESA cache")
            if ops["blocked"] or state["active"] is not None:
                raise IntegrityError("Stopped or ambiguous ESA request")
            if ops["shells"] != plan.shells[: len(ops["shells"])]:
                raise _IncompatiblePlan("Only append compatible shells")
            if (
                sum(a["charge"] for a in ops["attempts"]) != state["wire"]
                or state["wire"] != state["decoded"]
            ):
                raise IntegrityError("Unreconciled attempts")
            ops["shells"] = plan.shells
            self.ops = ops

    def dispatch(self, key, query, path, kind=None):
        j = self.journal
        ops = self.ops
        now = j.clock()
        seconds = _SECONDS - (now - ops["start"])
        if (
            not 1 < seconds <= _SECONDS
            or len(ops["attempts"]) >= _REQUESTS
            or max(j.state["wire"], j.state["decoded"]) + G.MAX_BODY > _BYTES
        ):
            raise A.ResourceLimit("ESA smoke limit")
        if now < ops["ready"]:
            raise A.Deferred(f"Retry at or after {ops['ready']}")
        j.admit()
        attempt = dict(
            key=key,
            query=query,
            time=now,
            charge=G.MAX_BODY,
            status="reserved",
        )
        options = {}
        if "ReturnedRows" in self.plan.limits:
            # Reserve the entire server envelope, including failed requests.
            limit = {
                "schema": len(_COLUMNS) + 1,
                "count": 2,
                "ids": _MAX_ROWS + 1,
                "rows": _POLICY["chunk"] + 1,
            }[kind]
            if (
                sum(a["maxrec"] for a in ops["attempts"]) + limit
                > self.plan.limits["ReturnedRows"]
            ):
                raise A.ResourceLimit("Returned row budget exhausted")
            options["maxrec"] = limit
            attempt.update(maxrec=limit, kind=kind)
        ops["attempts"].append(attempt)
        j.state["active"] = key
        for metric in ("wire", "decoded"):
            j.state[metric] += G.MAX_BODY
        j.save()
        try:
            body = j.transport.request(query, min(45, seconds - 1), **options)
        except A.Failure as error:
            if hasattr(error, "body"):
                name = f"rejection-{len(ops['attempts'])}.bin"
                A._write(A._path(self.plan.cache, name), error.body)
                attempt.update(
                    response=name,
                    bytes=len(error.body),
                    sha256=digest(error.body),
                )
            attempt["status"] = error.status
            attempt["retry_after"] = error.retry_after
            if (
                error.status in (429, 503)
                and sum(a["status"] in (429, 503) for a in ops["attempts"]) < 2
            ):
                now = j.clock()
                ops["ready"] = now + max(
                    5, A.retry_delay(error.retry_after, now)
                )
                j.state["active"] = None
                j.save()
                raise A.Deferred(
                    f"HTTP {error.status}, retry at or after {ops['ready']}"
                ) from error
            j.state["active"] = None
            ops["blocked"] = str(error.status)
            j.save()
            raise IntegrityError(f"Stopped on HTTP {error.status}") from error
        except (OSError, http.client.HTTPException, IntegrityError) as error:
            attempt["status"] = type(error).__name__
            j.save()
            raise IntegrityError(f"Uncertain ESA response: {error}") from error
        if (
            not isinstance(body, bytes)
            or len(body) >= G.MAX_BODY
            or j.clock() >= ops["start"] + _SECONDS
        ):
            raise IntegrityError("ESA envelope or time limit")
        A._write(path, body)
        attempt.update(status=200, charge=len(body))
        for metric in ("wire", "decoded"):
            j.state[metric] += len(body) - G.MAX_BODY
        ops["responses"][key] = digest(body)
        j.state["active"] = None
        j.save()
        return body

    def fetch(self, kind, query, shell=None, start=0, stop=G.END_ID):
        key = digest(canonical([_POLICY, G.SCHEMA, kind, query]))
        path = A._path(self.plan.cache, key + ".vot")
        if self.journal and key not in self.ops["responses"]:
            if path.exists():
                raise IntegrityError("Unaccounted ESA response")
            if self.pause_after_leaf and self.new_leaf:
                raise A.Deferred(
                    "Verified one new ESA leaf. Resume with the same plan."
                )
            body = self.dispatch(key, query, path, kind)
            self.new_leaf = kind == "rows"
        else:
            body = A._read(path)
        pin = digest(body)
        if self.journal and self.ops["responses"].get(key) != pin:
            raise IntegrityError("Changed response")
        self.evidence.append(dict(key=key, query=query, kind=kind, sha256=pin))
        if kind in ("rank-control", "rank-data"):
            return body
        if kind == "rows":
            try:
                return G.decode(body, shell, start, stop)
            except G.Overflow as error:
                raise IntegrityError(
                    "Unexpected overflow after count"
                ) from error
        return _values(kind, body, query)


def _leaves(ids, start=0, stop=G.END_ID):
    # A known rank pivot strictly decreases both nonempty child sizes.
    if len(ids) <= _POLICY["chunk"]:
        yield start, stop, ids
    else:
        mid = len(ids) // 2
        pivot = ids[mid]
        yield from _leaves(ids[:mid], start, pivot)
        yield from _leaves(ids[mid:], pivot, stop)


def _collect(plan, journal=None, pause_after_leaf=False):
    if "exterior" in plan.shells[0]:
        return _rank_prefix(plan, journal)
    if describe(plan)["minimum_requests"] > _REQUESTS:
        raise A.ResourceLimit("Too many ESA controls")
    session = _Session(plan, journal, pause_after_leaf)
    session.fetch("schema", _SCHEMA)
    partitions = []
    total = 0
    for stripe in plan.stripes:
        cells = []
        for original in plan.shells:
            shell = dict(original, stripe=list(stripe))
            query = G.query(shell, 0, G.END_ID)
            clause = query[query.index(" FROM ") :]
            count = session.fetch(
                "count", "SELECT " + _COUNT + clause.split(" ORDER BY")[0]
            )
            total += count[0]
            if total > _MAX_ROWS:
                raise A.ResourceLimit("Narrow the field before requesting IDs")
            cells.append((shell, clause, count))
        partitions.append(cells)
    if journal:
        # Count all remaining ID and data calls, discounting exact replays.
        needed = sum(
            1 + sum(1 for _ in _leaves(range(c[0])))
            for cells in partitions
            for _, _, c in cells
            if c[0]
        )
        prior = (
            len(session.ops["responses"]) - describe(plan)["minimum_requests"]
        )
        if needed - prior + len(session.ops["attempts"]) > _REQUESTS:
            raise A.ResourceLimit("ESA delivery cannot fit request budget")
    seen = set()
    datasets = []
    for cells in partitions:
        dataset = []
        for shell, clause, count in cells:
            n, _, _, _, first, last = count
            ids = session.fetch("ids", "SELECT source_id" + clause) if n else []
            if (
                len(ids) != n
                or (n and (ids[0] != first or ids[-1] != last))
                or seen.intersection(ids)
            ):
                raise IntegrityError("Population changed or duplicate ID")
            seen.update(ids)
            leaves = []
            for start, stop, expected in _leaves(ids):
                query = G.query(shell, start, stop)
                data = (
                    session.fetch("rows", query, shell, start, stop)
                    if expected
                    else b""
                )
                if G.validate(data, shell, start, stop) != list(
                    map(str, expected)
                ):
                    raise IntegrityError(
                        "Delivery differs from ordered ID control"
                    )
                leaves.append((start, stop, data))
            dataset.append((shell, ids, leaves))
        datasets.append(dataset)
    evidence = dict(
        plan=identity(plan), policy=_POLICY, responses=session.evidence
    )
    revision = "esa-local-" + digest(canonical(evidence))
    units = [
        _unit(plan, dataset, revision, journal is not None)
        for dataset in datasets
    ]
    return dict(
        **evidence,
        count=total,
        scope="ESA local delivery only",
        revision=revision,
        units=units,
    )


def _unit(plan, dataset, revision, write):
    """Create a pinned native unit. Row digests describe local delivery."""
    shells = [entry[0] for entry in dataset]
    unit = replace(plan, shells=shells, stripes=())
    if write:
        for shell, ids, leaves in dataset:
            data = b"".join(part for _, _, part in leaves)
            control = dict(
                shell=shell,
                revision=revision,
                ids=list(map(str, ids)),
                count=len(ids),
                epochs=[2017.5, 2017.5] if ids else [None, None],
                sha256=digest(data),
                rows={
                    str(sid): digest(
                        data[i * G.ROW.size : (i + 1) * G.ROW.size]
                    )
                    for i, sid in enumerate(ids)
                },
            )
            name = digest(canonical([revision, shell, "control"]))
            A._write(A._path(plan.cache, name + ".control"), canonical(control))
            _seal(
                plan.cache,
                shell,
                digest(canonical(control)),
                ids,
                iter(leaves),
                0,
                G.END_ID,
            )
        result = A._collect(unit, revision)
        A._write(unit.receipt, canonical(result))
    result = A.verify(unit)
    if result["revision"] != revision:
        raise IntegrityError("Wrong local receipt identity")
    for item, (_, ids, leaves) in zip(result["shells"], dataset):
        if len(item["leaves"]) != len(leaves):
            raise IntegrityError("Unexpected leaf count")
        for meta, (_, _, data) in zip(item["leaves"], leaves):
            if A._read(A._path(plan.cache, meta["key"] + ".rows")) != data:
                raise IntegrityError("Rows differ from TAP evidence")
    return dict(
        lower=shells[0]["stripe"][0],
        upper=shells[0]["stripe"][1],
        receipt=unit.receipt.name,
        sha256=digest(canonical(result)),
        count=result["count"],
    )


def _seal(cache, shell, control, ids, leaves, start, stop):
    descriptor = dict(
        control=control,
        first=str(start),
        stop=str(stop),
        query=G.query(shell, start, stop),
    )
    key = digest(canonical(descriptor))
    if len(ids) > _POLICY["chunk"]:
        A._write(A._path(cache, key + ".split"), canonical(descriptor))
        mid = len(ids) // 2
        pivot = ids[mid]
        _seal(cache, shell, control, ids[:mid], leaves, start, pivot)
        _seal(cache, shell, control, ids[mid:], leaves, pivot, stop)
    else:
        a, b, data = next(leaves)
        if (a, b) != (start, stop):
            raise IntegrityError("Unexpected partition")
        A._write(A._path(cache, key + ".rows"), data)
        A._write(
            A._path(cache, key + ".json"),
            canonical(dict(**descriptor, rows=len(ids), sha256=digest(data))),
        )


def verify(plan):
    body = A._read(plan.receipt)
    result = _collect(plan)
    if body != canonical(result):
        raise IntegrityError("ESA receipt mismatch")
    return result


def acquire(plan, transport=None, clock=time.time, *, pause_after_leaf=False):
    if "exterior" in plan.shells[0] and (
        transport is None or not plan.shells[0]["pilot"]
    ):
        raise A.Unavailable("No qualified live exterior transport")
    if plan.receipt.exists():
        return verify(plan)
    for directory in (plan.cache, plan.output):
        if directory.resolve() != directory:
            raise IntegrityError("Changed acquisition path")
        directory.mkdir(parents=True, exist_ok=True)
    with A.lease(plan.cache):
        journal = A.Journal(plan, transport or Transport(), clock)
        journal.admit(transfer=False)
        try:
            result = _collect(plan, journal, pause_after_leaf)
            if result != _collect(plan):
                raise IntegrityError("ESA evidence changed before publication")
        except _IncompatiblePlan:
            raise
        except IntegrityError:
            ops = journal.state["operations"]
            if "attempts" in ops and not ops.get("blocked"):
                ops["blocked"] = "Invalid or uncertain ESA evidence"
                journal.save()
            raise
        journal.admit(transfer=False)
        A._write(plan.receipt, canonical(result))
        return verify(plan)


def _rank_rows(body, query, shell, keys, seen, cursor):
    """Preserve wire order. The normal cone decoder sorts by ID."""
    declared, raw = G._stream(body, query_text=query)
    pos = 0
    data = bytearray()
    for expected_g, expected_id in keys:
        # Bound the copied slice to one fixed record and two origins.
        decoded = PageStream._science(
            raw[pos : pos + G._FIXED.size + 2 * (4 + 128)]
        )
        if decoded is None:
            raise IntegrityError("Missing exterior row")
        length, row = decoded
        pos += length
        sid, ra, dec, mag, *_ = G.ROW.unpack(row)
        # Apply the base row invariants without the inner-cone filter.
        G.validate(
            row,
            dict(cone=[0, 0, 180], magnitudes=[None, math.inf]),
            0,
            G.END_ID,
        )
        if (sid, mag) != (expected_id, expected_g) or G.separation(
            ra, dec, shell["cone"]
        ) <= shell["cone"][2] + 1e-10:
            raise IntegrityError("Invalid or ambiguous exterior rank")
        seen.add(sid)
        cursor = [mag.hex(), str(sid)]
        data.extend(row)
    if pos != len(raw) or declared not in (None, str(len(keys))):
        raise IntegrityError("Wrong exterior page length")
    return bytes(data), cursor


def _rank_prefix(plan, journal):
    """Rehearse a small prefix with an injected service, never a bulk sort."""
    shell = plan.shells[0]
    policy = _rank_policy(shell)
    pilot = policy["pilot"]
    if not pilot or (journal and isinstance(journal.transport, Transport)):
        raise A.Unavailable("Exterior ranking requires an offline pilot")
    session = _Session(plan, journal)
    session.fetch("schema", _SCHEMA)
    seen = set()
    cursor = None
    pages = []
    while len(seen) < pilot["MaxRows"]:
        top = min(pilot["PageRows"], pilot["MaxRows"] - len(seen))
        control = _rank_query(policy, top, cursor, control=True)
        query = _rank_query(policy, top, cursor)
        try:
            fields = [_COLUMNS[i] for i in (0, 3, 9)]
            declared, raw = G._stream(
                session.fetch("rank-control", control), fields, control
            )
            keys = []
            page_ids = set()
            last = (
                (float.fromhex(cursor[0]), int(cursor[1])) if cursor else None
            )
            for mask, sid, mag, epoch in struct.iter_unpack(">Bqfd", raw):
                if (
                    mask
                    or len(keys) >= top
                    or epoch != 2017.5
                    or not math.isfinite(mag)
                    or sid < 0
                    or sid in seen
                    or sid in page_ids
                    or (last is not None and (mag, sid) <= last)
                ):
                    raise IntegrityError("Invalid exterior control")
                last = (mag, sid)
                keys.append(last)
                page_ids.add(sid)
            if declared not in (None, str(len(keys))):
                raise IntegrityError("Wrong exterior control length")
            data, cursor = _rank_rows(
                session.fetch("rank-data", query),
                query,
                shell,
                keys,
                seen,
                cursor,
            )
        except (G.Overflow, ET.ParseError, struct.error, ValueError) as error:
            raise IntegrityError("Invalid exterior response") from error
        page = dict(
            plan=identity(plan),
            index=len(pages),
            cursor=cursor,
            count=len(keys),
            sha256=digest(data),
            responses=session.evidence[-2:],
        )
        name = identity(plan) + "-" + str(len(pages))
        for suffix, payload in ((".bin", data), (".json", canonical(page))):
            path = A._path(plan.cache, name + suffix)
            if journal and not path.exists():
                A._write(path, payload)
            if A._read(path) != payload:
                raise IntegrityError("Changed exterior page")
        pages.append(page)
        if len(keys) < top:
            break
    return dict(
        plan=identity(plan),
        policy=policy,
        responses=session.evidence,
        units=pages,
        count=len(seen),
        scope="Offline exterior pilot only",
        complete=False,
    )
