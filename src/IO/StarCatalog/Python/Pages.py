# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline-only local rank receipts. No CLI or default transport."""

import heapq
import io
import itertools
from bisect import bisect_right

from . import Acquisition as A
from . import Esa, Gaia, PageStream
from .Acquisition import canonical, digest
from .Gaia import IntegrityError

_SCOPE = "offline-local-rank"
_ROOT = "rank.json"


def _require(ok):
    if not ok:
        raise IntegrityError("Inconsistent offline rank evidence")


def _edges(controls, capacity):
    # At most 2000 records, sixteen sorted runs. Equal RAs stay together.
    values = [ra for control in controls for _, ra in control]
    runs = [sorted(values[i : i + 128]) for i in range(0, len(values), 128)]
    edges = [0.0]
    count = 0
    for ra, group in itertools.groupby(heapq.merge(*runs)):
        size = sum(1 for _ in group)
        if size > capacity:
            raise A.ResourceLimit("Cannot split equal RA")
        if count + size > capacity:
            edges.append(ra)
            count = 0
        count += size
    if len(edges) > 1024:
        raise A.ResourceLimit("Too many stripes")
    return edges + [360.0]


def _query(shell, kind, after, top):
    fields, clause = Gaia.query(shell, 0, Gaia.END_ID).split(" FROM ")
    if kind == "count":
        return "SELECT " + Esa._COUNT + " FROM " + clause
    columns = "source_id,ra" if kind == "ids" else fields[7:]
    if after >= 0:
        clause += f" AND source_id > {after}"
    return f"SELECT TOP {top} {columns} FROM {clause} ORDER BY source_id"


class _Delivery:
    def __init__(self, plan, journal, config, write):
        self.plan = plan
        self.journal = journal
        self.write = write
        self.pages = []
        self.ops = journal.state["operations"]
        if write:
            self.session = Esa._Session(plan, journal)
            if not self.ops["attempts"]:
                self.ops.setdefault("rank", config)
                journal.save()
        _require(self.ops.get("rank") == config)
        _require(self.ops["shells"] == plan.shells)
        _require(
            A._read(A._path(plan.cache, "esa.started"))
            == canonical(self.ops["family"])
        )
        _require(not self.ops["blocked"] and journal.state["active"] is None)

    def body(self, query):
        key = digest(query.encode())
        path = A._path(self.plan.cache, key + ".vot")
        if self.write and key not in self.ops["responses"]:
            _require(not path.exists())
            self.session.dispatch(key, query, path)
        body = A._read(path)
        _require(
            len(body) < Gaia.MAX_BODY
            and self.ops["responses"].get(key) == digest(body)
        )
        return body

    def fetch(self, kind, index=-1, after=-1, top=0):
        shell = self.plan.shells[index]
        query = (
            Esa._SCHEMA if kind == "schema" else _query(shell, kind, after, top)
        )
        body = self.body(query)
        status = "OK"
        if not top:
            values = Esa._values(kind, body, query)
            data = canonical(
                Gaia.SCHEMA if kind == "schema" else dict(values=values)
            )
        else:
            try:
                data = PageStream.decode(
                    io.BytesIO(body), shell, after, top, kind == "ids"
                )
            except Gaia.Overflow:
                data = b""
                status = "OVERFLOW"
        ordinal = len(self.pages)
        path = A._path(self.plan.cache, f"{ordinal}.page")
        if self.write:
            A._write(path, data)
        _require(A._read(path) == data)
        self.pages.append(
            [
                kind,
                index,
                after,
                top,
                status,
                digest(data),
                digest(body),
                query,
            ]
        )
        return (status, data) if top else values

    def stream(self, kind, index, top, n):
        control = kind == "ids"
        stride = PageStream.PAIR.size if control else Gaia.ROW.size
        after = -1
        count = 0
        while True:
            ordinal = len(self.pages)
            status, data = self.fetch(kind, index, after, top)
            if status == "OVERFLOW":
                _require(top > 1)
                top //= 2
                continue
            for offset in range(0, len(data), stride):
                count += 1
                _require(count <= n)
                row = data[offset : offset + stride]
                after = PageStream.PAIR.unpack_from(row)[0]
                yield [ordinal, offset // stride], row
            if len(data) < top * stride:
                _require(count == n)
                return

    def reconcile(self):
        state = self.journal.state
        attempts = self.ops["attempts"]
        _require(len(attempts) <= Esa._REQUESTS)
        costs = 0
        success = 0
        failed = False
        ready = self.ops["start"]
        for attempt in attempts:
            _require(
                ready <= attempt["time"] < self.ops["start"] + Esa._SECONDS
            )
            _require(success < len(self.pages))
            query = self.pages[success][-1]
            _require(
                attempt["query"] == query
                and attempt["key"] == digest(query.encode())
            )
            if attempt["status"] == 200:
                charge = len(self.body(query))
                success += 1
                ready = attempt["time"]
            else:
                _require(not failed and attempt["status"] in (429, 503))
                failed = True
                ready = attempt["time"] + max(
                    5, A.retry_delay(attempt["retry_after"], attempt["time"])
                )
                charge = Gaia.MAX_BODY
            _require(attempt["charge"] == charge)
            costs += charge
        _require(success == len(self.pages) == len(self.ops["responses"]))
        _require(state["wire"] == state["decoded"] == costs <= Esa._BYTES)


def _build(plan, journal, top, capacity, write):
    _require(not plan.stripes and 0 < len(plan.shells) <= 32)
    _require(type(top) is int and 1 <= top <= Esa._MAX_ROWS)
    _require(type(capacity) is int and 1 <= capacity <= A._MAX_IDS)
    config = [
        plan.shells[0]["cone"],
        [s["magnitudes"][1] for s in plan.shells],
        top,
        capacity,
    ]
    d = _Delivery(plan, journal, config, write)
    d.fetch("schema")
    counts = [d.fetch("count", i) for i in range(len(plan.shells))]
    total = sum(v[0] for v in counts)
    if total > Esa._MAX_ROWS:
        raise A.ResourceLimit("Field too large")
    # Each full last page also needs an empty terminal probe.
    minimum = 1 + len(counts) + 2 * sum(n[0] // top + 1 for n in counts)
    failures = len(d.ops["attempts"]) - len(d.ops["responses"])
    if minimum + failures > Esa._REQUESTS:
        raise A.ResourceLimit("Rank delivery exceeds the request cap")
    controls = []
    seen = set()
    for i, (n, _, _, _, first, last) in enumerate(counts):
        pairs = [
            PageStream.PAIR.unpack(row) for _, row in d.stream("ids", i, top, n)
        ]
        if n:
            _require((pairs[0][0], pairs[-1][0]) == (first, last))
        seen.update(sid for sid, _ in pairs)
        controls.append(pairs)
    _require(len(seen) == total)
    edges = _edges(controls, capacity)
    cells = [[[] for _ in counts] for _ in edges[:-1]]
    for i, pairs in enumerate(controls):
        for pair, (ref, row) in zip(
            pairs, d.stream("rows", i, top, len(pairs)), strict=True
        ):
            _require(row[:16] == PageStream.PAIR.pack(*pair))
            cells[bisect_right(edges, pair[1]) - 1][i].append((ref, row))
    units = []
    for u, cell in enumerate(cells):
        shells = []
        for rows in cell:
            leaves = []
            for _, _, part in Esa._leaves(rows):
                leaves.append(
                    [
                        digest(b"".join(row for _, row in part)),
                        [ref for ref, _ in part],
                    ]
                )
            shells.append(leaves)
        units.append([edges[u], edges[u + 1], shells])
    d.reconcile()
    return canonical(
        dict(
            version=3,
            scope=_SCOPE,
            config=config,
            count=total,
            journal=digest(A._read(journal.path)),
            pages=d.pages,
            units=units,
        )
    )


def verify(plan, pin):
    """Replay raw evidence from a dedicated cache without a provider."""
    body = A._read(A._path(plan.cache, _ROOT))
    _require(digest(body) == pin)
    root = A._json(body)
    _require(root.get("version") == 3 and root.get("scope") == _SCOPE)
    journal = A.Journal(plan, None, None)
    _require(_build(plan, journal, *root["config"][2:], False) == body)
    return root


def prepare(plan, service, clock, *, top=512, capacity=32768):
    """Test-only producer for an unstriped plan and simulated TAP replies."""
    _require(service is not None and not isinstance(service, Esa.Transport))
    for path in (plan.cache, plan.output):
        path.mkdir(parents=True, exist_ok=True)
    with A.lease(plan.cache):
        root = A._path(plan.cache, _ROOT)
        if root.exists():
            raise IntegrityError("Use verify with the original external pin")
        journal = A.Journal(plan, service, clock)
        journal.admit(transfer=False)
        body = _build(plan, journal, top, capacity, True)
        _require(_build(plan, journal, top, capacity, False) == body)
        journal.admit(transfer=False)
        A._write(root, body)
        return digest(body)
