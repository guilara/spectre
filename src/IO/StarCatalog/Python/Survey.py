# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Disjoint Gaia DR4 magnitude bands for the LMC and its complement."""

import base64
import collections
import math
import re
import struct
from decimal import Decimal
from xml.etree import ElementTree as ET

from . import Esa as E
from . import Gaia as G
from . import PageStream as P
from .Acquisition import canonical as dump
from .Acquisition import digest as sha
from .Gaia import IntegrityError

CONE = (81.28, -69.78, 12.0)
OUT = (
    "0 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', 81.28, -69.78,"
    " 12.0))"
)
TABLE = "gaiadr4.gaia_source"
COLUMNS = ", ".join("g." + f[0] for f in G.SCHEMA["fields"])
ROW_FIELDS = G.SCHEMA["fields"]
GKEY = [ROW_FIELDS[0], ROW_FIELDS[3], E._COLUMNS[-1]]
CAP = 44000
TABLE_QUERY = (
    "SELECT schema_name, table_name, description, size FROM tap_schema.tables"
    " WHERE table_name = 'gaiadr4.gaia_source'"
)


def need(ok, why):
    if not ok:
        raise IntegrityError(why)


def root(population):
    need(population in ("Original", "Exterior"), "Unknown population")
    return (
        " FROM "
        + TABLE
        + " AS g WHERE "
        + (OUT if population == "Exterior" else "1" + OUT[1:])
    )


def stream(body, fields, q):
    need(len(body) <= 24 << 20, "response too large")
    # Retain the maintained status, namespace, query and schema checks.
    m = re.search(rb"<STREAM\s+encoding=['\"]base64['\"]\s*>", body)
    need(m and body.count(b"<STREAM") == 1, "stream count")
    end = body.index(b"</STREAM>", m.end())
    n, empty = G._stream(body[: m.end()] + body[end:], fields, q)
    need(not empty, "header")
    raw = bytearray()
    tail = b""
    for i in range(m.end(), end, 65536):
        text = tail + b"".join(body[i : min(i + 65536, end)].split())
        size = max(0, ((len(text) - 4) // 4) * 4)
        need(b"=" not in text[:size], "early base64 terminator")
        raw.extend(base64.b64decode(text[:size], validate=True))
        tail = text[size:]
    raw.extend(base64.b64decode(tail, validate=True))
    return n, raw


def fixed(body, fields, q, fmt):
    n, b = stream(body, fields, q)
    out = []
    for mask, *row in struct.iter_unpack(fmt, b):
        need(not mask and len(out) < 49999, "NULL or record limit")
        out.append(tuple(row))
    need(n is None or n == str(len(out)), "declared rows")
    return out


def table_check(body, q):
    fields = [
        (name, "char", "")
        for name in ["schema_name", "table_name", "description"]
    ] + [("size", "long", "")]
    n, b = stream(body, fields, q)
    need(n in (None, "1") and b[0] == 0, "table metadata")
    pos = 1
    values = []
    for i in range(3):
        size = struct.unpack_from(">I", b, pos)[0]
        pos += 4
        values.append(b[pos : pos + size].decode())
        pos += size
    need(
        values[:2] == ["gaiadr4", TABLE]
        and struct.unpack(">q", b[pos:]) == (2000033276,),
        "release or table drift",
    )


def pred(lo, hi):
    return (
        "" if lo is None else f" AND g.phot_g_mean_mag >= {lo}"
    ) + f" AND g.phot_g_mean_mag < {hi}"


def groups(h, scale, lo, hi, cap=CAP):
    acc = {}
    a = lo
    total = 0
    for i, n in sorted(h.items()):
        need(0 < n <= cap, "oversized individual magnitude bin")
        if total + n > cap:
            yield a, i / scale, acc
            a = i / scale
            acc = {}
            total = 0
        acc[i] = n
        total += n
    if acc:
        yield a, hi, acc


def keyval(sid, mag, lo, hi):
    need(
        0 <= sid < G.END_ID
        and math.isfinite(mag)
        and mag < hi
        and (lo is None or mag >= lo),
        "key range",
    )


def control(body, q, lo, hi, h, scale):
    keys = fixed(body, GKEY, q, ">Bqfd")
    need(len(keys) == sum(h.values()) <= CAP, "independent ID count")
    seen = set()
    hist = collections.Counter()
    for i, m, epoch in keys:
        keyval(i, m, lo, hi)
        need(epoch == 2017.5 and i not in seen, "duplicate control ID or epoch")
        seen.add(i)
        hist[math.floor(m * scale)] += 1
    need(hist == h, "group control mismatch")
    return sorted((i, m) for i, m, _ in keys)


def science(body, q, keys, lo, hi, population):
    n, raw = stream(body, ROW_FIELDS, q)
    need(n is None or n == str(len(keys)), "science count")
    pos = 0
    rows = []
    for _ in keys:
        decoded = P._science(raw[pos : pos + 318])
        need(decoded, "truncated row")
        length, row = decoded
        pos += length
        rows.append((G.ROW.unpack(row)[0], row))
    need(pos == len(raw), "extra records")
    data = b"".join(r for i, r in sorted(rows))
    actual = G.validate(
        data, dict(cone=[0, 0, 180], magnitudes=[lo, hi]), 0, G.END_ID
    )
    need(len(actual) == len(keys), "science cardinality")
    for (sid, mag), (i, r, d, m, *_) in zip(keys, G.ROW.iter_unpack(data)):
        need(
            (i, m) == (sid, mag)
            and (
                G.separation(r, d, CONE) <= 12
                if population == "Original"
                else G.separation(r, d, CONE) > 12
            ),
            "ID/G mismatch or ambiguous seam",
        )
    return data


def winners(keys, remain):
    need(0 < remain <= len(keys), "selection size")
    return sorted(sorted(keys, key=lambda x: (x[1], x[0]))[:remain])


def count(fetch, common):
    q = "SELECT " + E._COUNT + common
    return E._values("count", fetch(q), q)


def histogram(fetch, common, lo, hi, scale):
    q = (
        f"SELECT t.mbin, COUNT(*) AS n FROM (SELECT FLOOR({scale} *"
        " g.phot_g_mean_mag) AS mbin"
        + common
        + ") AS t GROUP BY t.mbin"
    )
    rows = fixed(
        fetch(q), [("mbin", "double", ""), ("n", "long", "")], q, ">Bdq"
    )
    h = {}
    for i, n in sorted(rows):
        need(
            math.isfinite(i)
            and int(i) == i
            and n > 0
            and (lo is None or lo <= i / scale)
            and i / scale < hi
            and i not in h,
            "histogram",
        )
        h[int(i)] = n
    return h


def tie_proof(fetch, common, keys, take):
    end, mag = sorted(keys, key=lambda x: (x[1], x[0]))[take - 1]
    value = format(Decimal.from_float(mag), "f")
    below = sum(m < mag for i, m in keys)
    tied = sum(m == mag for i, m in keys)
    probes = [
        (f"g.phot_g_mean_mag < {value}", below),
        (f"g.phot_g_mean_mag = {value}", tied),
        (f"g.phot_g_mean_mag = {value} AND g.source_id <= {end}", take - below),
    ]
    for clause, n in probes:
        need(
            count(fetch, common + " AND " + clause)[0] == n,
            "server boundary precision",
        )
    return [value, str(end), below, tied, take - below]


def select_partition(fetch, population, a, b, h, scale, remaining):
    """Parse and independently check a complete group before taking a prefix."""
    common = root(population) + pred(a, b)
    qc = "SELECT g.source_id, g.phot_g_mean_mag, g.ref_epoch" + common
    qs = "SELECT " + COLUMNS + common
    keys = control(fetch(qc), qc, a, b, h, scale)
    take = len(keys) if remaining is None else min(remaining, len(keys))
    chosen = winners(keys, take)
    tie = tie_proof(fetch, common, keys, take) if remaining == take else None
    data = science(fetch(qs), qs, keys, a, b, population)
    ids = {i for i, m in chosen}
    payload = b"".join(
        data[j * 56 : j * 56 + 56] for j, (i, m) in enumerate(keys) if i in ids
    )
    return (
        dict(
            limits=[a, b],
            hist={str(i): n for i, n in h.items()},
            scale=scale,
            control=qc,
            science=qs,
            count=take,
            total=len(keys),
            first=str(chosen[0][0]),
            last=str(chosen[-1][0]),
            tie=tie,
            sha256=sha(payload),
            schema=G.SCHEMA,
        ),
        payload,
    )


def metadata(fetch):
    table_check(fetch(TABLE_QUERY), TABLE_QUERY)
    E._values("schema", fetch(E._SCHEMA), E._SCHEMA)


MODEL = (
    "/archive/documentation/GDR4/Gaia_archive/chap_datamodel/"
    "sec_dm_main_source_catalogue/ssec_dm_gaia_source.html"
)
MODEL_SHA = "bdb2c2420055141630114a02f2176786fc1eae3accaa5cfc53c2a836929bd0d3"
CAPABILITIES = "/tap-server/tap/capabilities"


def service_limits(body):
    need(
        ET.fromstring(body).findtext(".//{*}outputLimit/{*}hard") == "50000"
        and b"ADQL" in body
        and b"CONTAINS" in body,
        "service limits",
    )


def epoch_model(body):
    need(
        sha(body) == MODEL_SHA and b"J2017.5" in body and b"TCB" in body,
        "epoch model drift",
    )
