# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Chronological photon requests and standalone version-one HDF5 tables."""

import hashlib
from dataclasses import dataclass
from enum import IntEnum

import h5py
import numpy as np

if __package__:
    from .ReadBeams import cache_key, cache_reusable
else:
    from ReadBeams import cache_key, cache_reusable


class Stop(IntEnum):
    Source = 0
    EnergyLimit = 1
    EscapeRadius = 2
    TimeLimit = 3
    SupportEnd = 4
    TrialLimit = 5
    QueryLimit = 6
    RootLimit = 7
    Unavailable = 8
    InvalidData = 9
    Failed = 10
    Ambiguous = 11


class Reason(IntEnum):
    Valid = 0
    NotRequested = 1
    Pole = 2
    Missing = 3
    Grazing = 4
    Boundary = 5
    SideFailure = 6
    ReadoutFailure = 7
    IllConditioned = 8
    Mixed = 9
    NotSmooth = 10
    Ambiguous = 11


class Assessment(IntEnum):
    Crossing = 0
    ModelAbsent = 1
    NumericalMiss = 2
    Incomplete = 3


def assessment(evidence):
    """Only EmptySupport establishes model absence. No darkness inference."""
    return Assessment(evidence)


_ROW = dict(
    Direction=(3,),
    Axes=(2, 3),
    PixelJacobian=(2, 2),
    Reason=(),
    Jacobian=(2, 3),
    SphereColumns=(2, 7),
    TimeColumns=(2,),
)
_WORK = "Attempts Trials Accepted Rejected Queries RootWork Probes".split()
_FLAGS = (
    "Outward Grazing Ambiguous AtSource AtEnergy AtEscape "
    "AtSupportEnd AtTimeLimit Boundary"
).split()
_MEMBER = dict(Launch=(7,), Event=(7,), Safe=(7,), Sky=(3,), Searched=(2,))
_MEMBER.update(
    dict.fromkeys(
        _WORK
        + _FLAGS
        + (
            "Stop Visibility Evidence Assessment Energy EventEpoch SafeEpoch "
            "DiagnosticEpoch Elapsed Uncertainty"
        ).split(),
        (),
    )
)
_POLICY = "PhotonEvents/v1/EuclideanOutward/Closed/Independent"


def _check(ok):
    if not np.all(ok):
        raise ValueError("Inconsistent photon event data or request")


def _indices(*values):
    for x in values:
        _check(isinstance(x, (int, np.integer)) and 0 <= x < 2**53)


def _samples(samples, meta):
    a = np.asarray(samples)
    if a.shape == (0,):
        return np.empty((0, 4))
    _check(a.ndim == 2 and a.shape[1] == 4 and a.dtype.kind in "iuf")
    _check(np.isfinite(a))
    _check(
        (a[:, :2] >= 0) & (a[:, :2] < 2**53) & (a[:, :2] == np.floor(a[:, :2]))
    )
    _check(a[:, 0] < meta["NumRays"])
    _check(len(set(map(tuple, a[:, :2]))) == len(a))
    return np.array(a, dtype=np.float64, order="C", copy=True)


def _partition(size, rank, ranks):
    _indices(rank, ranks)
    _check(rank < ranks)
    q, r = divmod(size, ranks)
    first = q * rank + min(rank, r)
    return slice(first, first + q + int(rank < r))


@dataclass(frozen=True)
class Request:
    """Immutable scene and ordered (parent, ID, right, down) manifest."""

    key: str
    batch: int
    samples: tuple


def plan(session, policy, samples, batch=0):
    from ._Pybindings import event_metadata

    meta, key = event_metadata(session, policy)
    _indices(batch)
    _check(cache_reusable(meta) and key == cache_key(meta))
    return Request(key, batch, tuple(map(tuple, _samples(samples, meta))))


def _arrays(n, m):
    return {
        **{k: np.full((n, *s), np.nan) for k, s in _ROW.items()},
        **{k: np.full((n, m, *s), np.nan) for k, s in _MEMBER.items()},
    }


@dataclass
class Events:
    metadata: dict
    request: Request
    rank: int
    ranks: int
    arrays: dict
    # Batch number and count in concatenation order, including empty batches.
    batches: tuple = ()

    @property
    def samples(self):
        a = _samples(self.request.samples, self.metadata)
        return a[_partition(len(a), self.rank, self.ranks)].copy()

    def work(self):
        """Per-sample and local batch totals, accumulated with Python ints."""
        totals = {
            k: self.arrays[k].astype(np.uint64).astype(object).sum(axis=1)
            for k in _WORK
        }
        return totals, {k: sum(v) for k, v in totals.items()}

    def lookup(self, samples, key):
        """Return owning arrays in request order. Reject inexact offsets."""
        _check(key == self.request.key)
        have = self.samples
        index = {tuple(s[:2]): i for i, s in enumerate(have)}
        want = _samples(samples, self.metadata)
        rows = np.array([index[tuple(s[:2])] for s in want], dtype=int)
        _check(have[rows] == want)
        return {k: v[rows] for k, v in self.arrays.items()}


def execute(session, policy, request, rank=0, ranks=1):
    from ._Pybindings import _event_rows, event_metadata

    meta, key = event_metadata(session, policy)
    _indices(request.batch)
    _check(key == request.key == cache_key(meta))
    a = _samples(request.samples, meta)
    part = _partition(len(a), rank, ranks)
    first, rows = _event_rows(
        session, policy, key, request.batch, a, rank, ranks
    )
    _check(first == part.start and len(rows) == part.stop - part.start)
    m = 5 if meta["EventMethod"] == "Fan" else 1
    arrays = _arrays(len(rows), m)
    for i, (fields, members) in enumerate(rows):
        for k, v in fields.items():
            if v is not None:
                arrays[k][i] = v
        for j, member in enumerate(members):
            for k, v in member.items():
                if v is not None:
                    arrays[k][i, j] = v
    result = Events(meta, request, rank, ranks, arrays)
    validate(result)
    return result


def _present(values, mask):
    _check(np.isfinite(values[mask]))
    _check(np.isnan(values[~mask]))


def validate(table):
    """Validate one complete rank, including optional state and outcome masks."""
    d = table.arrays
    meta = table.metadata
    _indices(table.request.batch)
    _check(cache_reusable(meta) and cache_key(meta) == table.request.key)
    _check(
        meta["SchemaName"] == "SpECTRE PhotonEvents"
        and meta["SchemaVersion"] == 1
    )
    _check(
        meta["Evolution"]
        == ("DOPRI5/21" if meta["EventMethod"] == "Tangent" else "DOPRI5/7")
    )
    _check(
        meta["Projection"]
        in ("Perspective(OpeningAngle)", "Spherical(AngularExtent)")
    )
    for k in (
        "AbsTol",
        "RelTol",
        "LengthScale",
        "StencilScale",
        "TargetRadius",
    ):
        _check(np.isfinite(meta[k]) and meta[k] > 0)
    for k in ("Epoch", "IntegrationTime", "Frame", "NumRays"):
        _check(np.isfinite(meta[k]))
    for name in (
        "CameraPosition",
        "CameraFourVelocity",
        "CameraForward",
        "CameraUp",
        "CameraRight",
    ):
        for axis in ("XYZ" if name == "CameraPosition" else "TXYZ"):
            _check(np.isfinite(meta[name + axis]))
    method = meta["EventMethod"]
    _check(
        meta["EventPolicy"] == _POLICY and method in ("Ray", "Tangent", "Fan")
    )
    _check(("EmitFirst" in meta) == ("EmitLast" in meta))
    lo, hi = meta.get("EmitFirst", -np.inf), meta.get("EmitLast", np.inf)
    _check(lo <= hi)
    if "EmitFirst" in meta:
        _check(np.isfinite([lo, hi]))
    for k in ("MaxQueries", "MaxRootWork", "MaxTrials"):
        _check(0 <= meta[k] < 2**53 and meta[k] == int(meta[k]))
    _check(("FanSpacing" in meta) == (method == "Fan"))
    if method == "Fan":
        _check(0 < meta["FanSpacing"] <= 1)
    if "MaxRedshift" in meta:
        _check(np.isfinite(meta["MaxRedshift"]))
    else:
        _check(d["AtEnergy"] == 0)
    if np.isnan(meta["EscapeRadius"]):
        _check(d["AtEscape"] == 0)
    epoch = meta["Epoch"]
    end = epoch - meta["IntegrationTime"]
    _check(np.isfinite(end) and end < epoch and meta["TargetRadius"] > 0)
    m = 5 if method == "Fan" else 1
    n = len(table.samples)
    expected = {
        **{k: (n, *s) for k, s in _ROW.items()},
        **{k: (n, m, *s) for k, s in _MEMBER.items()},
    }
    _check(d.keys() == expected.keys())
    for k, v in d.items():
        _check(v.dtype == np.float64 and v.shape == expected[k])
        _check(~np.isinf(v))
    for k in (
        _WORK
        + _FLAGS
        + ["Stop", "Evidence", "Visibility", "Assessment", "Reason"]
    ):
        v = d[k]
        _check((0 <= v) & (v < 2**53) & (v == np.floor(v)))
    for k in _FLAGS:
        _check(d[k] <= 1)
    reason = d["Reason"]
    valid = reason == Reason.Valid
    pole = reason == Reason.Pole
    _check(reason <= Reason.Ambiguous)
    _check(d["Attempts"] <= (2 if method == "Tangent" else 1))
    _check((d["Attempts"] == 0) == pole[:, None])
    if "RestartCenter" in meta:
        _check(method == "Tangent" and meta["RestartCenter"] == 0)
        _check(d["Attempts"] <= 1)
        _check(d["Stop"][reason == Reason.SideFailure] == Stop.Failed)
    else:
        _check((d["Attempts"] == 2) == (reason == 6)[:, None])
    for field in ("Trials", "RootWork", "Queries"):
        _check(d[field] <= meta["Max" + field])
    _check(d["Probes"] <= d["Queries"])
    _check(d["Accepted"] + d["Rejected"] <= d["Trials"])
    stop = d["Stop"]
    _check(stop <= Stop.Ambiguous)
    hit = stop == Stop.Source
    launched = d["Attempts"] > 0
    empty = (stop == 4) & (lo > epoch)
    event = (stop <= 4) & ~empty
    safe = np.isfinite(d["SafeEpoch"])
    _check(stop[~launched] == 10)
    for k in _WORK + _FLAGS:
        _check(d[k][~launched] == 0)
    _check(~event | safe)
    _check(~empty | safe)
    _check(~safe | launched)
    _check((stop == 11) == d["Ambiguous"])
    _check(hit == d["AtSource"])
    _check((stop != 1) | (d["AtEnergy"] == 1))
    _check((stop != 2) | (d["AtEscape"] == 1))
    _check(~hit | (d["Outward"] == 1))
    _check((d["Outward"] == 0) | hit | (d["AtEscape"] == 1))
    _check(
        (d["Grazing"] == 0)
        | hit
        | (d["AtEscape"] == 1)
        | (stop == Stop.Ambiguous)
    )
    _check((stop != Stop.TimeLimit) | (lo < end))
    _check((stop != Stop.SupportEnd) | np.isfinite(lo))
    _check((stop != Stop.QueryLimit) | np.isfinite(d["DiagnosticEpoch"]))
    if lo > epoch:
        _check(~safe | empty)
    _check(d["Visibility"] == np.where(hit, 0, np.where(stop == 4, 1, 2)))
    evidence = np.select([hit, empty, stop == 4], [0, 1, 2], 3)
    _check(evidence == d["Evidence"])
    _check(d["Assessment"] == evidence)
    for k in ("Launch", "Energy", "Elapsed", "Uncertainty", "Searched"):
        _present(d[k], launched)
    _check(d["Energy"][launched] > 0)
    _check(np.isnan(d["DiagnosticEpoch"][~launched]))
    _check(d["Trials"][stop == 5] == meta["MaxTrials"])
    _check(d["Queries"][stop == 6] == meta["MaxQueries"])
    _check(d["RootWork"][stop == 7] == meta["MaxRootWork"])
    _check(d["Uncertainty"][launched & ~event] == 0)
    _check(d["Probes"][~launched] == 0)
    if method != "Tangent":
        _check(d["Probes"] == 0)
    if "MaxRedshift" in meta:
        energy = (stop == 1) & (d["Elapsed"] > 0)
        _check(
            np.isclose(
                d["Event"][energy, 6],
                meta["MaxRedshift"],
                rtol=1e-7,
                atol=1e-10,
            )
        )
    if np.isfinite(meta["EscapeRadius"]):
        _check(meta["EscapeRadius"] > 0)
        escape = (stop == 2) & (d["Elapsed"] > 0)
        _check(
            np.isclose(
                np.linalg.norm(d["Event"][escape, :3], axis=1),
                meta["EscapeRadius"],
                rtol=1e-7,
                atol=1e-12,
            )
        )
    _check(d["Uncertainty"][launched] >= 0)
    _present(d["Safe"], safe)
    for k in ("EventEpoch", "Event"):
        _present(d[k], event)
    norm = np.linalg.norm(d["Event"][..., 3:6], axis=-1)
    usable = hit & (norm > 0) & np.isfinite(norm)
    _present(d["Sky"], usable)
    t = d["EventEpoch"]
    _check((t[hit] >= lo) & (t[hit] <= hi))
    _check(t[(stop == 4) & event] == lo)
    _check(t[stop == 3] == end)
    _check(~(d["AtEnergy"] == 1) | ((stop == 1) | hit))
    _check(~(d["AtEscape"] == 1) | ((stop == 2) | (stop == 1) | hit))
    boundary = (
        (d["AtEnergy"] == 1) | (d["AtEscape"] == 1) | (t == end) | (t == epoch)
    )
    if "EmitFirst" in meta:
        boundary |= (abs(t - lo) <= d["Uncertainty"]) | (
            abs(t - hi) <= d["Uncertainty"]
        )
    _check(d["Boundary"] == (hit & boundary))
    _check(d["Launch"][launched, 6] == 0)
    for i, axis in enumerate("XYZ"):
        _check(d["Launch"][launched, i] == meta["CameraPosition" + axis])
    _check(d["AtTimeLimit"] == (t == end))
    _check(d["AtSupportEnd"] == (t == lo))
    _check(d["SafeEpoch"][event] >= t[event])
    _check(d["SafeEpoch"][safe] <= epoch)
    last = np.where(event, t, np.where(safe, d["SafeEpoch"], epoch))
    _check(last >= end)
    _check(d["Searched"][..., 0][launched] == epoch)
    _check(d["Searched"][..., 1][launched] == last[launched])
    _check(d["Elapsed"][launched] == epoch - last[launched])
    _check(
        np.isclose(
            np.linalg.norm(d["Event"][hit, :3], axis=1),
            meta["TargetRadius"],
            rtol=1e-7,
            atol=1e-12,
        )
    )
    momentum = d["Event"][usable, 3:6]
    _check(
        np.isclose(
            d["Sky"][usable],
            -momentum / np.linalg.norm(momentum, axis=1)[:, None],
            atol=1e-12,
            rtol=1e-12,
        )
    )
    _present(d["Axes"], ~pole)
    _present(d["PixelJacobian"], ~pole)
    _check(np.isfinite(d["Direction"]))
    axes = d["Axes"][~pole]
    _check(
        np.isclose(
            np.cross(axes[:, 0], axes[:, 1]),
            d["Direction"][~pole],
            rtol=0,
            atol=1e-10,
        )
    )
    _present(d["Jacobian"], valid)
    _present(d["TimeColumns"], valid & (method == "Tangent"))
    _present(d["SphereColumns"], valid & (method == "Tangent"))
    _check((reason[~pole] == 1) == (method == "Ray"))
    if method == "Tangent":
        _check(hit[np.isin(reason, [5, 7, 8])])
        _check(d["Boundary"][reason == 5] == 1)
        _check(~np.isin(reason, [9, 10]))
    if method == "Fan":
        _check(~np.isin(reason, [3, 6, 7, 8]))
        _check(hit[reason == 10])
        _check(np.any(~usable[reason == 9], axis=1))
    _check(np.any(d["Grazing"][reason == 4], axis=1))
    _check(np.any(d["Ambiguous"][reason == 11], axis=1))
    _check(np.any(d["Boundary"][reason == 5], axis=1))
    _check(~usable[reason == 3])
    _check(np.isnan(d["DiagnosticEpoch"][valid]))
    if method == "Tangent":
        _check(d["Ambiguous"][reason == 3] == 0)
        _check(np.isfinite(d["DiagnosticEpoch"][reason == 7]))
        _check(d["Grazing"][reason == 5] == 0)
    if method == "Fan":
        _check(np.all(usable[reason == 10], axis=1))
    _check(usable[valid])
    _check((d["Boundary"][valid] + d["Grazing"][valid]) == 0)


def _digest(table):
    h = hashlib.sha256(table.request.key.encode())
    h.update(
        np.array(
            [table.rank, table.ranks, table.request.batch], dtype="<u8"
        ).tobytes()
    )
    h.update(
        _samples(table.request.samples, table.metadata).astype("<f8").tobytes()
    )
    for name, v in sorted(table.arrays.items()):
        h.update(name.encode())
        h.update(v.astype("<f8").tobytes())
    return h.hexdigest()


def write_events(path, table):
    validate(table)
    _check(len(table.batches) <= 1)
    with h5py.File(path, "x") as f:
        g = f.create_group("PhotonEvents")
        g.attrs.update(
            Version=1,
            Key=table.request.key,
            Batch=table.request.batch,
            Rank=table.rank,
            Ranks=table.ranks,
            Digest=_digest(table),
        )
        g.create_group("Scene").attrs.update(table.metadata)
        g["Manifest"] = _samples(table.request.samples, table.metadata)
        rows = g.create_group("Rows")
        for k, v in table.arrays.items():
            rows[k] = v


def _read(path):
    with h5py.File(path, "r") as f:
        _check(set(f) == {"PhotonEvents"})
        g = f["PhotonEvents"]
        a = g.attrs
        _check(a["Version"] == 1)
        meta = dict(g["Scene"].attrs)
        request = Request(
            a["Key"],
            a["Batch"],
            tuple(map(tuple, _samples(g["Manifest"][()], meta))),
        )
        table = Events(
            meta,
            request,
            a["Rank"],
            a["Ranks"],
            {k: v[()] for k, v in g["Rows"].items()},
        )
        validate(table)
        _check(a["Digest"] == _digest(table))
        return table


def read_events(paths, expected_key=None, requests=None):
    """Merge complete batches in batch then original request order."""
    tables = sorted(map(_read, paths), key=lambda t: (t.request.batch, t.rank))
    _check(bool(tables))
    first = tables[0]
    key = first.request.key
    _check(expected_key is None or key == expected_key)
    batches = {}
    for t in tables:
        _check(t.request.key == key)
        batch = batches.setdefault(t.request.batch, [])
        _check(t.rank == len(batch))
        if batch:
            _check(t.request == batch[0].request and t.ranks == batch[0].ranks)
        batch.append(t)
    if requests is not None:
        _check(tuple(requests) == tuple(b[0].request for b in batches.values()))
    for batch in batches.values():
        _check(len(batch) == batch[0].ranks)
    samples = tuple(
        s for batch in batches.values() for s in batch[0].request.samples
    )
    merged = Events(
        first.metadata,
        Request(key, first.request.batch, samples),
        0,
        1,
        {
            k: np.concatenate([t.arrays[k] for t in tables])
            for k in first.arrays
        },
    )
    merged.batches = tuple(
        (int(k), len(b[0].request.samples)) for k, b in batches.items()
    )
    validate(merged)
    return merged


def _request_digest(request):
    h = hashlib.sha256(request.key.encode())
    h.update(np.array([request.batch], dtype="<u8").tobytes())
    h.update(np.asarray(request.samples, dtype="<f8").tobytes())
    return h.hexdigest()


def write_request(path, request):
    """Save an immutable plan to distribute to independent ranks."""
    _indices(request.batch)
    with h5py.File(path, "x") as f:
        g = f.create_group("PhotonRequest")
        g.attrs.update(
            Version=1,
            Key=request.key,
            Batch=request.batch,
            Digest=_request_digest(request),
        )
        g["Manifest"] = np.asarray(request.samples, dtype=float).reshape(-1, 4)


def read_request(path, session, policy):
    """Validate the exact manifest and live configuration before dispatch."""
    with h5py.File(path, "r") as f:
        g = f["PhotonRequest"]
        a = g.attrs
        _check(a["Version"] == 1)
        request = plan(session, policy, g["Manifest"][()], a["Batch"])
        _check(
            request.key == a["Key"] and _request_digest(request) == a["Digest"]
        )
        return request
