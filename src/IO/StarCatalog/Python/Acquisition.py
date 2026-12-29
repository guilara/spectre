# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Local acquisition journal. Only an injected transport can issue requests."""

import fcntl
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
from contextlib import contextmanager
from datetime import timezone
from email.utils import parsedate_to_datetime
from pathlib import Path

from . import Gaia
from .Gaia import IntegrityError

_GIB = 1 << 30
_MAX_FILE = 4 << 20
_MAX_IDS = 32768
_MAX_LEAVES = 128


class Deferred(Exception):
    """Resume the same request later."""


class ResourceLimit(Exception):
    """The operation cannot be admitted under its limits."""


class Unavailable(Exception):
    """The requested capability is absent."""


class Failure(Exception):
    """Transport failure. Only definite rejections allow POST retries."""

    def __init__(self, status, retry_after=None):
        self.status = status
        self.retry_after = retry_after


def canonical(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def _path(root, name):
    if root.resolve() != root:
        raise IntegrityError("Acquisition directory changed")
    if not re.fullmatch("[a-zA-Z0-9_-]+[.][a-z]+", name):
        raise IntegrityError("Unsafe artifact name")
    path = root / name
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise IntegrityError("Unsafe acquisition artifact")
    return path


def _read(path):
    with path.open("rb") as source:
        data = source.read(_MAX_FILE + 1)
    if len(data) > _MAX_FILE:
        raise IntegrityError("Oversized artifact")
    return data


def _json(data):
    try:
        obj = json.loads(data)
        if not isinstance(obj, dict) or canonical(obj) != data:
            raise IntegrityError("Noncanonical metadata")
        return obj
    except (ValueError, RecursionError) as error:
        raise IntegrityError("Invalid metadata") from error


def _sync(directory):
    fd = os.open(directory, os.O_DIRECTORY | os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _write(path, data, replace=False):
    """Sync bytes and install without clobbering a previous publication."""
    if len(data) > _MAX_FILE:
        raise ResourceLimit("Artifact exceeds acquisition v1 bound")
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
    private = Path(tmp.name)
    try:
        if _read(private) != data:
            raise IntegrityError("Staging readback failed")
        if replace:
            os.replace(private, path)
        else:
            try:
                os.link(private, path)
            except FileExistsError:
                if _read(path) != data:
                    raise IntegrityError("Conflicting immutable artifact")
        _sync(path.parent)
    finally:
        private.unlink(missing_ok=True)


@contextmanager
def lease(cache):
    """Use one nonblocking local POSIX lease per cache."""
    with _path(cache, "writer.lock").open("ab") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise Deferred("Cache already has a writer") from error
        yield


def retry_delay(value, now):
    if value is None:
        return 0
    try:
        if str(value).isdigit():
            return int(value)
        when = parsedate_to_datetime(value)
        if when.tzinfo is None:
            when = when.replace(tzinfo=timezone.utc)
        return max(0, when.timestamp() - now)
    except (ValueError, TypeError, OverflowError) as error:
        raise IntegrityError("Invalid Retry-After") from error


class Journal:
    """One synchronous caller, one outstanding asynchronous remote job.

    transport.request(action, query, job, limit) returns bounded bytes.
    Failure signals a definite response. A timeout has uncertain delivery.
    """

    def __init__(self, plan, transport, clock):
        self.plan = plan
        self.transport = transport
        self.clock = clock
        self.path = _path(plan.cache, "journal.json")
        self.state = dict(
            version=1, wire=0, decoded=0, metadata=0, operations={}, active=None
        )
        if self.path.exists():
            record = _json(_read(self.path))
            state = record.get("state")
            if (
                not isinstance(state, dict)
                or state.keys() != self.state.keys()
                or state["version"] != 1
                or record.get("sha256") != digest(canonical(state))
            ):
                raise IntegrityError("Invalid journal")
            self.state = state

    def save(self):
        _write(
            self.path,
            canonical(
                dict(state=self.state, sha256=digest(canonical(self.state)))
            ),
            True,
        )

    def admit(self, transfer=True):
        limits = self.plan.limits
        if (
            transfer
            and self.state["wire"] + Gaia.MAX_BODY
            > limits["TransferGiB"] * _GIB
        ):
            raise ResourceLimit("Transfer budget exhausted")
        # Conservative working allowance for the bounded in-memory controls,
        # decoder, journal updates and publication on either filesystem.
        if limits["MemoryGiB"] * _GIB < 128 << 20:
            raise ResourceLimit("Need 128 MiB working memory")
        used = 0
        for root in (self.plan.cache, self.plan.output):
            if shutil.disk_usage(root).free < limits["MinFreeGiB"] * _GIB + (
                32 << 20
            ):
                raise ResourceLimit("Insufficient filesystem headroom")
            used += sum(item.lstat().st_size for item in root.iterdir())
        if used + (32 << 20) > limits["DiskGiB"] * _GIB:
            raise ResourceLimit("Disk budget exhausted")

    def call(self, key, action, query):
        self.admit()
        state = self.state
        if state["active"] not in (None, key):
            raise Deferred("Resume the outstanding request first")
        op = state["operations"].setdefault(
            key,
            dict(
                query=query,
                job=None,
                attempts=0,
                failures=0,
                ready=0,
                intent=None,
                blocked=None,
            ),
        )
        if op["query"] != query:
            raise IntegrityError("Changed journal query")
        if op["intent"] == "submit":
            raise Deferred("Ambiguous submission requires reconciliation")
        if op["blocked"]:
            raise IntegrityError(op["blocked"])
        if op["attempts"] >= 32 or op["failures"] >= 5:
            raise Deferred("Persistent retry limit reached")
        if op["ready"] > self.clock():
            raise Deferred(f"Retry at or after {op['ready']}")
        op["attempts"] += 1
        op["intent"] = action
        state["active"] = key
        state["wire"] += Gaia.MAX_BODY
        state["decoded"] += Gaia.MAX_BODY
        if action != "result":
            state["metadata"] += Gaia.MAX_BODY
        self.save()
        try:
            body = self.transport.request(
                action, query, op["job"], Gaia.MAX_BODY
            )
        except (Failure, TimeoutError) as error:
            if isinstance(error, TimeoutError) and action == "submit":
                raise Deferred(
                    "Ambiguous submission requires reconciliation"
                ) from error
            op["intent"] = None
            op["failures"] += 1
            status = getattr(error, "status", 408)
            if status in (404, 410) and op["job"]:
                op["job"] = None
            elif status not in (408, 429, 500, 502, 503, 504):
                op["blocked"] = f"Permanent transport failure {status}"
                self.save()
                raise IntegrityError(op["blocked"]) from error
            now = self.clock()
            op["ready"] = now + max(
                5 * 2 ** (op["failures"] - 1),
                retry_delay(getattr(error, "retry_after", None), now),
            )
            self.save()
            raise Deferred(
                f"Transport {status}, retry after {op['ready']}"
            ) from error
        if not isinstance(body, bytes) or len(body) > Gaia.MAX_BODY:
            raise IntegrityError("Transport violated body bound")
        state["wire"] += len(body) - Gaia.MAX_BODY
        # Uncompressed protocol. Include metadata and conservatively budget
        # base64 expansion buffers by charging the whole envelope.
        state["decoded"] += len(body) - Gaia.MAX_BODY
        if action != "result":
            state["metadata"] += len(body) - Gaia.MAX_BODY
        op["intent"] = None
        if action == "submit":
            if not re.fullmatch(rb"[a-zA-Z0-9_-]{1,128}", body):
                raise IntegrityError("Missing job identity")
            op["job"] = body.decode("ascii")
        if action == "poll" and body in (b"QUEUED", b"EXECUTING", b"PENDING"):
            op["ready"] = self.clock() + 5
            self.save()
            raise Deferred("Job pending")
        if action == "poll" and body != b"COMPLETED":
            op["blocked"] = "Invalid or failed job phase"
        if action in ("control", "result") or (
            action == "poll" and body in (b"ERROR", b"ABORTED")
        ):
            state["active"] = None
        self.save()
        if op["blocked"]:
            raise IntegrityError(op["blocked"])
        return body

    def result(self, key, query):
        if not self.state["operations"].get(key, {}).get("job"):
            self.call(key, "submit", query)
        self.call(key, "poll", query)
        return self.call(key, "result", query)


def _control(shell, revision, cache, journal):
    key = digest(canonical([revision, shell, "control"]))
    path = _path(cache, key + ".control")
    if path.exists():
        body = _read(path)
    elif journal:
        body = journal.call(key, "control", Gaia.query(shell, 0, Gaia.END_ID))
    else:
        raise IntegrityError("Missing independent control")
    control = _json(body)
    ids = control.get("ids")
    if (
        control.get("revision") != revision
        or canonical(control.get("shell")) != canonical(shell)
        or not isinstance(ids, list)
        or control.get("epochs") != ([2017.5, 2017.5] if ids else [None, None])
        or type(control.get("count")) is not int
        or control.get("count") != len(ids)
        or not all(isinstance(i, str) for i in ids)
        or not isinstance(control.get("sha256"), str)
        or not re.fullmatch("[a-f0-9]{64}", control["sha256"])
        or not isinstance(control.get("rows"), dict)
        or set(control["rows"]) != set(ids)
    ):
        raise IntegrityError("Control identity or count mismatch")
    if len(ids) > _MAX_IDS:
        raise ResourceLimit("Control exceeds fixture qualification")
    previous = -1
    for sid in ids:
        if (
            not isinstance(sid, str)
            or not re.fullmatch("0|[1-9][0-9]{0,18}", sid)
            or not previous < int(sid) < Gaia.END_ID
            or not isinstance(control["rows"][sid], str)
            or not re.fullmatch("[a-f0-9]{64}", control["rows"][sid])
        ):
            raise IntegrityError("Invalid control IDs")
        previous = int(sid)
    if journal:
        journal.admit(transfer=False)
    if not path.exists():
        _write(path, body)
    return control


def _partition(
    cache, journal, shell, control, start, stop, ids, leaves, hasher
):
    """Replay the same split tree during acquisition and verification."""
    if len(leaves) >= _MAX_LEAVES:
        raise ResourceLimit("Too many fixture partitions")
    adql = Gaia.query(shell, start, stop)
    descriptor = dict(
        query=adql,
        first=str(start),
        stop=str(stop),
        control=digest(canonical(control)),
    )
    key = digest(canonical(descriptor))
    split = _path(cache, key + ".split")
    data_path = _path(cache, key + ".rows")
    receipt = _path(cache, key + ".json")
    if not split.exists() and not receipt.exists():
        if not journal:
            raise IntegrityError("Missing sealed leaf")
        journal.admit(transfer=False)
        try:
            if len(ids) >= Gaia.MAXREC:
                raise Gaia.Overflow
            if data_path.exists():
                # The private receipt may have been interrupted after linking
                # the rows. Recheck all expected IDs and bytes before adoption.
                data = _read(data_path)
            elif ids:
                body = journal.result(key, adql)
                data = Gaia.decode(body, shell, start, stop)
            else:
                data = b""
        except Gaia.Overflow:
            if len(ids) < 2:
                raise IntegrityError("Unsplittable overflow")
            _write(split, canonical(descriptor))
        else:
            if Gaia.validate(data, shell, start, stop) != ids or any(
                control["rows"][sid]
                != digest(data[i * Gaia.ROW.size : (i + 1) * Gaia.ROW.size])
                for i, sid in enumerate(ids)
            ):
                raise IntegrityError("Leaf differs from expected IDs")
            _write(data_path, data)
            _write(
                receipt,
                canonical(
                    dict(**descriptor, rows=len(ids), sha256=digest(data))
                ),
            )
    if split.exists():
        if (
            len(ids) < 2
            or receipt.exists()
            or data_path.exists()
            or _read(split) != canonical(descriptor)
        ):
            raise IntegrityError("Invalid split tree")
        mid = len(ids) // 2
        pivot = int(ids[mid])
        for a, b, part in ((start, pivot, ids[:mid]), (pivot, stop, ids[mid:])):
            _partition(
                cache, journal, shell, control, a, b, part, leaves, hasher
            )
        return
    data = _read(data_path)
    meta = dict(**descriptor, rows=len(ids), sha256=digest(data))
    if (
        _read(receipt) != canonical(meta)
        or Gaia.validate(data, shell, start, stop) != ids
    ):
        raise IntegrityError("Corrupt or incomplete leaf")
    hasher.update(data)
    leaves.append(dict(key=key, receipt=digest(canonical(meta))))


def _collect(plan, revision, journal=None):
    seen = set()
    results = []
    for shell in plan.shells:
        control = _control(shell, revision, plan.cache, journal)
        ids = control["ids"]
        if seen.intersection(ids):
            raise IntegrityError("Duplicate source across shells")
        seen.update(ids)
        if len(seen) > _MAX_IDS:
            raise ResourceLimit("Fixture acquisition row limit")
        leaves = []
        hasher = hashlib.sha256()
        _partition(
            plan.cache,
            journal,
            shell,
            control,
            0,
            Gaia.END_ID,
            ids,
            leaves,
            hasher,
        )
        if hasher.hexdigest() != control["sha256"]:
            raise IntegrityError("Observation content differs from control")
        results.append(
            dict(shell=shell, control=digest(canonical(control)), leaves=leaves)
        )
    live = "stripe" in plan.shells[0]
    return dict(
        version=2 if live else 1,
        scope="esa-local-delivery" if live else "base-observations",
        revision=revision,
        count=len(seen),
        ids=digest(canonical(sorted(seen, key=int))),
        shells=results,
    )


def verify(plan):
    """Verify receipt, coverage and each immutable payload without a writer."""
    try:
        body = _read(plan.receipt)
        revision = _json(body).get("revision")
        if not isinstance(revision, str) or not revision:
            raise IntegrityError("Missing revision")
        expected = _collect(plan, revision)
        if canonical(expected) != body:
            raise IntegrityError("Acquisition receipt mismatch")
        return expected
    except FileNotFoundError as error:
        raise IntegrityError(
            "Missing acquisition receipt or artifact"
        ) from error


def acquire(plan, transport=None, clock=time.time):
    if plan.receipt.exists():
        result = verify(plan)
        if transport and result["revision"] != transport.revision:
            raise IntegrityError("Different archive revision")
        return result
    if transport is None:
        raise Unavailable("Live acquisition disabled. No verified receipt.")
    revision = transport.revision
    if not isinstance(revision, str) or not revision or len(revision) > 128:
        raise IntegrityError("Invalid snapshot")
    for directory in (plan.cache, plan.output):
        if directory.resolve() != directory:
            raise IntegrityError("Acquisition directory changed")
        directory.mkdir(parents=True, exist_ok=True)
    with lease(plan.cache):
        journal = Journal(plan, transport, clock)
        journal.admit(transfer=False)
        result = _collect(plan, revision, journal)
        if revision != transport.revision or result != _collect(plan, revision):
            raise IntegrityError("Snapshot changed before publication")
        journal.admit(transfer=False)
        _write(plan.receipt, canonical(result))
        return verify(plan)


def family_receipt(base, family, expected_ids, records):
    """Bind a separately complete supplemental family to exact base IDs.

    Records are (decimal ID, opaque bytes). Missing values must be represented
    by the family codec inside a present record.
    """
    if not all(
        isinstance(i, str) and re.fullmatch("0|[1-9][0-9]{0,18}", i)
        for i in expected_ids
    ):
        raise IntegrityError("Invalid supplemental identifiers")
    expected = set(expected_ids)
    if (
        not family
        or family == "base"
        or len(expected) != base["count"]
        or digest(canonical(sorted(expected, key=int))) != base["ids"]
        or len(expected) != len(expected_ids)
    ):
        raise IntegrityError("Invalid family or expected population")
    values = {}
    for sid, data in records:
        if sid not in expected or sid in values or not isinstance(data, bytes):
            raise IntegrityError("Duplicate or unexpected supplemental record")
        values[sid] = digest(data)
    if values.keys() != expected:
        raise IntegrityError("Incomplete supplemental family")
    return dict(
        version=1,
        family=family,
        base=digest(canonical(base)),
        count=len(values),
        sha256=digest(canonical(values)),
    )
