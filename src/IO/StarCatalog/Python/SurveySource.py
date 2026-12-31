# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Read-only readers for independently pinned, stationary acquisition trees."""

import io
import json
import math
import re
import struct
from pathlib import Path

import numpy as np

from . import Acquisition, Gaia
from . import Survey as Q
from .Survey import dump, need, sha

ROW = np.dtype(
    [
        (f[0], d)
        for f, d in zip(
            Gaia.SCHEMA["fields"],
            ["<i8", "<f8", "<f8", "<f4", "<f8", "<f8", "<f8", "u1", "u1"],
        )
    ]
    + [("null_mask", "<u2")]
)
MAX_ROWS = 1024 * 32768


def checked(path, pin, limit=4 << 20):
    need(
        path.is_file() and path.stat().st_size <= limit,
        "missing or oversized " + str(path),
    )
    data = path.read_bytes()
    need(sha(data) == pin, "checksum " + str(path))
    return data


def child(root, name):
    p = root / name
    need(
        not Path(name).is_absolute()
        and ".." not in Path(name).parts
        and p.resolve() == p
        and p.is_relative_to(root),
        "unsafe path",
    )
    return p


def envelope(data):
    obj = Acquisition._json(data)
    need(sha(dump(obj["state"])) == obj["sha256"], "state checksum")
    return obj["state"]


def original(root, doc, evidence):
    hashes = {}
    for line in checked(root / "SHA256SUMS", evidence).decode().splitlines():
        digest, name = line.split("  ", 1)
        hashes[name.removeprefix("./")] = digest

    def data(name):
        return checked(child(root, name), hashes[name])

    def read(name):
        return json.loads(data(name))

    Q.epoch_model(data("preflight/doc_dm_gaia_source.html"))
    Q.table_check(data("preflight/tables.vot"), Q.TABLE_QUERY)
    cfg = doc["config"]
    need(
        read("manifests/catalogue.json") == doc
        and read("gates/gate_2b2.json")["pass"] is True,
        "unverified Original",
    )
    need(
        sha(dump(cfg)) == doc["config_sha"]
        and cfg["table"] == Q.TABLE
        and cfg["release"] == "Gaia DR4"
        and cfg["radius_outer_deg"] == 12
        and cfg["center_icrs_deg"] == list(Q.CONE[:2]),
        "Original release",
    )
    need(
        cfg["store_dtype"] == [list(z) for z in ROW.descr]
        and [cfg["origin_codes"][k] for k in ROW.names[7:9]]
        == Gaia.SCHEMA["origins"],
        "layout",
    )
    columns = {
        v["column_name"]: [v["datatype"], v["unit"]]
        for v in read("preflight/preflight.json")["columns"]["rows"]
    }
    need(
        all(columns[n] == [t, u] for n, t, u in Gaia.SCHEMA["fields"]), "units"
    )
    need(set(doc["slabs"]) == {"s0", "s1", "s2"}, "slabs")
    parts = []
    for j, (a, b) in enumerate([(None, 18), (18, 19), (19, 20.5)]):
        slab = "s" + str(j)
        item = doc["slabs"][slab]
        prefix = "controls/final_" + slab + "_r12"
        control = read(prefix + ".json")
        ctl = control["columns"]
        fields = [
            (v["name"], v["datatype"], v["unit"] or "")
            for v in control["fields"]
        ]
        query = control["query"].replace(chr(10), " ")
        n, raw = Q.stream(data(prefix + ".vot"), fields, query)
        fmt = {"float": "f", "double": "d", "long": "q"}
        values = struct.unpack(
            ">3s" + "".join(fmt[t] for _, t, _ in fields), raw
        )
        need(
            n in (None, "1")
            and values[0] == bytes(3)
            and all(ctl[k] == [v] for (k, _, _), v in zip(fields, values[1:])),
            "aggregate replay",
        )
        need(
            ctl["min_epoch"] == ctl["max_epoch"] == [2017.5]
            and ctl["n"] == [item["rows"]],
            "Original controls",
        )
        group = read(item["manifest"])
        need(
            hashes[item["manifest"]] == item["sha256"]
            and group["mag_interval"] == [a, b]
            and group["config_sha"] == doc["config_sha"]
            and group["region"]
            == dict(
                center_icrs_deg=list(Q.CONE[:2]), inclusive=True, radius_deg=12
            ),
            "slab identity",
        )
        start = None
        total = 0
        for part in group["shards"]:
            n = part["rows"]
            need(
                part["lo"] == start and n == part["expected"], "range or count"
            )
            start = part["hi"]
            if part["kind"] == "gap":
                need(not n and part["file"] is None, "gap")
                continue
            name = part["file"]
            receipt = read(name[:-4] + ".receipt.json")
            need(
                part["kind"] == "data"
                and all(
                    receipt[k] == part[k]
                    for k in (
                        "file",
                        "file_sha256",
                        "rows",
                        "response_sha256",
                        "lo",
                        "hi",
                    )
                )
                and Q.OUT[1:] in receipt["query"]
                and "1 = CONTAINS" in receipt["query"]
                and hashes[name] == part["file_sha256"],
                "shard receipt",
            )
            total += n
            parts.append(
                dict(
                    file=name,
                    count=n,
                    sha256=hashes[name],
                    limits=[a, b],
                    ids=[part["lo"], part["hi"]],
                )
            )
        need(
            total == item["rows"]
            and start is None
            and len(group["shards"]) == item["shards"],
            "incomplete slab",
        )
    return parts


class Cached:
    def __init__(self, root, manifest):
        self.root = root
        self.wire = manifest["wire"]

    def get(self, k):
        return checked(
            child(self.root, "wire/" + k + ".vot"), self.wire[k], 24 << 20
        )

    def __call__(self, q, version=None):
        k = sha(q.encode() if version is None else dump([version, q]))
        need(
            checked(child(self.root, "queries/" + k + ".adql"), sha(q.encode()))
            == q.encode(),
            "query",
        )
        return self.get(k)


def campaign(root, m, replay):
    policy = m["policy"]
    historical = "format" not in m
    pop = "Exterior" if historical else m["population"]
    need(
        (historical or m["format"] == "GaiaSurvey1")
        and policy["schema"] == Gaia.SCHEMA,
        "source version",
    )
    Q.root(pop)
    cached = Cached(root, m)
    for k in m["wire"]:
        need(re.fullmatch("[0-9a-f]{64}", k), "wire key")
        cached.get(k)
    Q.service_limits(cached.get(sha(Q.CAPABILITIES.encode())))
    for version in [0, "final"]:
        Q.metadata(lambda q: cached(q, version))
        Q.epoch_model(cached.get(sha(dump([version, Q.MODEL]))))
    if historical:
        need(policy["exterior"] == Q.OUT, "ownership")
    else:
        need(
            policy["population"] == pop
            and policy["ownership"] == Q.root(pop)
            and sha(dump(policy)) == m["identity"],
            "policy mismatch",
        )
    parts = []
    for k, pin in m["parts"].items():
        need(re.fullmatch("[0-9a-f]{64}", k), "partition key")
        part = json.loads(checked(child(root, "parts/" + k + ".json"), pin))
        need(
            part["identity"] == m["identity"]
            and part["file"] == "parts/" + k + ".rows"
            and part["schema"] == Gaia.SCHEMA,
            "receipt identity",
        )
        parts.append(part)
    parts.sort(key=lambda v: v["limits"][1])
    need(
        m["rows"] == sum(r["count"] for r in parts)
        and 0 < m["rows"] <= MAX_ROWS,
        "inventory size",
    )
    ranked = pop == "Exterior"
    if ranked:
        need(m["rows"] == policy["target"], "rank length")
    else:
        need(m["bands"][-1]["hi"] == 20.5, "incomplete cone")
    pos = total = 0
    edge = None
    for j, band in enumerate(m["bands"]):
        lo, hi, scale = band["lo"], band["hi"], band["scale"]
        need(
            lo == edge and (lo is None or hi > lo) and scale in [1024, 8192],
            "band order",
        )
        edge = hi
        common = Q.root(pop) + Q.pred(lo, hi)
        agg = Q.count(cached, common)
        h = Q.histogram(cached, common, lo, hi, scale)
        need(sum(h.values()) == band["n"] == agg[0], "band controls")
        if not historical:
            need(
                Q.count(lambda q: cached(q, "after"), common) == agg,
                "band drift",
            )
        for a, b, sub in Q.groups(h, scale, lo, hi):
            need(pos < len(parts), "omitted partition")
            r = parts[pos]
            take = min(m["rows"] - total, sum(sub.values()))
            need(
                r["limits"] == [a, b]
                and r["hist"] == {str(i): n for i, n in sub.items()}
                and r["scale"] == scale
                and r["total"] == sum(sub.values())
                and r["count"] == take
                and (take == r["total"] or ranked),
                "partition coverage",
            )
            crossing = ranked and total + take == m["rows"]
            need((r["tie"] is not None) == crossing, "unexpected tie")
            if crossing or replay == "all" or (replay == "edges" and pos == 0):
                expected, payload = Q.select_partition(
                    cached,
                    pop,
                    a,
                    b,
                    sub,
                    scale,
                    m["rows"] - total if ranked else None,
                )
                need(
                    all(r[k] == v for k, v in expected.items())
                    and checked(child(root, r["file"]), r["sha256"]) == payload,
                    "replay mismatch",
                )
            total += take
            pos += 1
            if crossing:
                need(j == len(m["bands"]) - 1, "post-cut band")
                break
    need(pos == len(parts) and total == m["rows"], "unused partition")
    return pop, parts


def read_partition(root, r):
    data = checked(child(root, r["file"]), r["sha256"])
    if r["file"].endswith(".npy"):
        src = io.BytesIO(data)
        x = np.load(src, allow_pickle=False)
        need(
            src.tell() == len(data) and x.dtype == ROW and x.ndim == 1,
            "NPY contract",
        )
    else:
        x = np.frombuffer(data, ROW)
        if r["count"] == r["total"]:
            indices, counts = np.unique(
                np.floor(
                    x["phot_g_mean_mag"].astype(float) * r["scale"]
                ).astype(int),
                return_counts=True,
            )
            need(
                dict(zip(map(str, indices), counts)) == r["hist"],
                "stored histogram",
            )
    need(0 < len(x) == r["count"] <= Q.CAP, "partition size")
    return x


def validate_rows(x, pop, r):
    ids = x["source_id"]
    mag = x["phot_g_mean_mag"].astype(float)
    null = x["null_mask"]
    a, b = r["limits"]
    need(
        int(ids[-1]) < Gaia.END_ID
        and ids[0] >= 0
        and np.all(ids[1:] > ids[:-1])
        and np.isfinite(mag).all()
        and mag.max() < b
        and (a is None or mag.min() >= a),
        "key order or magnitude",
    )
    if "ids" in r:
        lo, hi = r["ids"]
        need(
            (lo is None or ids[0] >= lo) and (hi is None or ids[-1] < hi),
            "ID range",
        )
    else:
        need(
            str(ids[0]) == r["first"] and str(ids[-1]) == r["last"],
            "ID endpoints",
        )
    need(not (null & 0xFE0F).any(), "null mask")
    for i, name in enumerate(ROW.names[4:9], 4):
        v = x[name]
        missing = (null & (1 << i)) != 0
        if i <= 6:
            need(
                np.isnan(v[missing]).all() and np.isfinite(v[~missing]).all(),
                "rate",
            )
        else:
            need(
                (v[missing] == 0).all()
                and (
                    (v[~missing] > 0)
                    & (v[~missing] <= len(Gaia.SCHEMA["origins"][i - 7]))
                ).all(),
                "origin",
            )
    ra = x["ra"]
    dec = x["dec"]
    need(((ra >= 0) & (ra < 360) & (abs(dec) <= 90)).all(), "coordinates")
    l, d, d0 = (
        np.radians(ra - Q.CONE[0]),
        np.radians(dec),
        math.radians(Q.CONE[1]),
    )
    sep = np.degrees(
        np.arctan2(
            np.hypot(
                np.cos(d) * np.sin(l),
                math.cos(d0) * np.sin(d) - math.sin(d0) * np.cos(d) * np.cos(l),
            ),
            math.sin(d0) * np.sin(d) + math.cos(d0) * np.cos(d) * np.cos(l),
        )
    )
    for i in np.flatnonzero(abs(sep - 12) < 1e-9):
        sep[i] = Gaia.separation(ra[i], dec[i], Q.CONE)
    need(((sep <= 12) == (pop == "Original")).all(), "ownership")


def validate_source_manifest(path, pin, evidence=None, replay="edges"):
    """Return canonical partitions and sorted keys after validation."""
    path = Path(path).resolve()
    raw = checked(path, pin)
    if path.name == "catalogue.json":
        root = path.parent.parent
        need(
            evidence and path == root / "manifests/catalogue.json",
            "need Original SHA256SUMS pin",
        )
        pop = "Original"
        parts = original(root, json.loads(raw), evidence)
        wire = 0
    else:
        root = path.parent
        m = envelope(raw)
        pop, parts = campaign(root, m, replay)
        wire = len(m["wire"])
    n = sum(r["count"] for r in parts)
    need(
        0 < n <= MAX_ROWS and len({r["file"] for r in parts}) == len(parts),
        "inventory",
    )
    keys = np.empty(n, dtype="<i8")
    i = 0
    for r in parts:
        x = read_partition(root, r)
        validate_rows(x, pop, r)
        keys[i : i + len(x)] = x["source_id"]
        i += len(x)
    keys.sort()
    need(np.all(keys[1:] > keys[:-1]), "duplicate parent IDs")
    return root, pop, parts, keys, wire
