# Distributed under the MIT License.
# See LICENSE.txt for details.

"""DR4 base-family wire and canonical row contracts."""

import base64
import math
import struct
import xml.etree.ElementTree as ET

# Native archive precision, without native padding. Null bit i refers to
# field i, independent of the big-endian VOTable bitmap.
ROW = struct.Struct("<qddfdddBBH")
_FIXED = struct.Struct(">Hqddfddd")
MAXREC = 4096
MAX_BODY = 1 << 20
END_ID = 1 << 63
_ORIGINS = [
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
]
_FIELDS = [
    ["source_id", "long", ""],
    ["ra", "double", "deg"],
    ["dec", "double", "deg"],
    ["phot_g_mean_mag", "float", "mag"],
    *[
        [f"phot_{band}_mean_flux", "double", "'electron'.s**-1"]
        for band in ("g", "bp", "rp")
    ],
    ["g_photometry_origin", "char", ""],
    ["colour_origin", "char", ""],
]
SCHEMA = dict(
    release="GaiaDR4",
    table="gaiadr4.gaia_source",
    frame="ICRS",
    epoch="J2017.5 TCB",
    fields=_FIELDS,
    origins=_ORIGINS,
    layout=ROW.format,
    family="base-v1",
)


class IntegrityError(Exception):
    """Untrusted response or inconsistent local data."""


class Overflow(Exception):
    """The query needs smaller disjoint ranges."""


def query(shell, start, stop):
    """Generate ADQL only from validated numeric inputs and fixed names."""
    x, y, r = shell["cone"]
    lo, hi = shell["magnitudes"]
    predicates = [
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},{r}))",
        f"phot_g_mean_mag < {hi}",
        f"source_id >= {start}",
    ]
    # The exclusive end sentinel is outside the signed ADQL long domain.
    if stop != END_ID:
        predicates.append(f"source_id < {stop}")
    if lo is not None:
        predicates.append(f"phot_g_mean_mag >= {lo}")
    if "stripe" in shell:
        a, b = shell["stripe"]
        predicates.extend([f"ra >= {a}", f"ra < {b}"])
    return (
        "SELECT "
        + ",".join(f[0] for f in _FIELDS)
        + " FROM "
        + SCHEMA["table"]
        + " WHERE "
        + " AND ".join(predicates)
        + (" ORDER BY source_id" if "stripe" in shell else "")
    )


def separation(ra, dec, cone):
    """Great-circle distance in degrees, stable near poles and wrap."""
    x, y, _ = cone
    a, b, t = map(math.radians, (dec, y, math.remainder(ra - x, 360)))
    east = math.cos(a) * math.sin(t)
    north = math.cos(b) * math.sin(a) - math.sin(b) * math.cos(a) * math.cos(t)
    dot = math.sin(a) * math.sin(b) + math.cos(a) * math.cos(b) * math.cos(t)
    return math.degrees(math.atan2(math.hypot(east, north), dot))


def validate(data, shell, start, stop):
    """Check canonical records again on every read, including offline."""
    if len(data) % ROW.size:
        raise IntegrityError("Partial record")
    ids = []
    lo, hi = shell["magnitudes"]
    for sid, ra, dec, mag, g, bp, rp, go, co, null in ROW.iter_unpack(data):
        if not (start <= sid < stop and (not ids or sid > int(ids[-1]))):
            raise IntegrityError("Duplicate, unordered or out-of-range ID")
        if not (
            0 <= ra < 360
            and -90 <= dec <= 90
            and mag < hi
            and math.isfinite(mag)
            and (lo is None or mag >= lo)
        ):
            raise IntegrityError("Invalid position or magnitude")
        if "stripe" in shell:
            left, right = shell["stripe"]
            if not left <= ra < right:
                raise IntegrityError("Wrong RA stripe")
        cone = shell["cone"]
        if separation(ra, dec, cone) > cone[2] + 1e-10:
            raise IntegrityError("Outside cone")
        if null & ~0x1F0:
            raise IntegrityError("Invalid null mask")
        for i, v in enumerate((g, bp, rp), 4):
            if not (math.isnan(v) if null & (1 << i) else math.isfinite(v)):
                raise IntegrityError("Invalid flux or null")
        for i, v in enumerate((go, co)):
            if not (
                v == 0 if null & (128 << i) else 1 <= v <= len(_ORIGINS[i])
            ):
                raise IntegrityError("Invalid origin")
        ids.append(str(sid))
    return ids


def _stream(body, fields_expected=_FIELDS, query_text=None):
    if len(body) > MAX_BODY or b"<!" in body or b"\0" in body:
        raise IntegrityError("Unbounded or unsupported XML")
    root = ET.fromstring(body.decode("utf-8"))
    namespace, _, name = root.tag.rpartition("}")
    if name != "VOTABLE" or namespace not in (
        "",
        "{http://www.ivoa.net/xml/VOTable/v1.3",
    ):
        raise IntegrityError("Wrong VOTable namespace")
    for node in root.iter():
        ns, _, tag = node.tag.rpartition("}")
        if ns != namespace:
            raise IntegrityError("Mixed XML namespaces")
        node.tag = tag
    resources = root.findall("RESOURCE")
    # ESA appends a DataLink service descriptor for source_id. It has
    # no rows. Never follow its URL or interpret it as a second result.
    if len(resources) == 2 and query_text is not None:
        meta = resources[1]
        if (
            meta.get("type") == "meta"
            and meta.get("utype") == "adhoc:service"
            and meta.get("name") == "ancillary"
            and [
                p.get("value")
                for p in meta.findall("PARAM")
                if p.get("name") == "standardID"
            ]
            == ["ivo://ivoa.net/std/DataLink#links-1.0"]
            and all(
                node.tag in ("DESCRIPTION", "GROUP", "PARAM")
                for node in meta.iter()
                if node is not meta
            )
        ):
            resources = resources[:1]
    if len(resources) != 1 or resources[0].get("type") != "results":
        raise IntegrityError("Expected one results resource")
    resource = resources[0]
    statuses = [i for i in root.iter("INFO") if i.get("name") == "QUERY_STATUS"]
    if query_text is not None:
        echoes = [
            i.get("value")
            for i in root.iter("INFO")
            if i.get("name") == "QUERY"
        ]
        if echoes and echoes != [query_text]:
            raise IntegrityError("Wrong TAP query echo")
    if (
        not statuses
        or (
            query_text is None and statuses[0] is not next(iter(resource), None)
        )
        or statuses[0] not in resource
        or any(
            item.tag != "INFO"
            for item in list(resource)[: list(resource).index(statuses[0])]
        )
    ):
        raise IntegrityError("Missing initial query status")
    if any(i.get("value") not in ("OK", "OVERFLOW") for i in statuses):
        raise IntegrityError("TAP query failed")
    if len(statuses) > 2 or (
        len(statuses) == 2 and statuses[-1] is not resource[-1]
    ):
        raise IntegrityError("Unexpected status placement")
    if any(i.get("value") == "OVERFLOW" for i in statuses):
        raise Overflow
    tables = resource.findall("TABLE")
    if len(tables) != 1 or len(list(root.iter("TABLE"))) != 1:
        raise IntegrityError("Expected one table")
    table = tables[0]
    fields = table.findall("FIELD")
    if len(fields) != len(fields_expected):
        raise IntegrityError("Wrong field count")
    for field, (key, kind, unit) in zip(fields, fields_expected):
        if (
            field.get("name") != key
            or field.get("datatype") != kind
            or field.get("unit", "") != unit
            or field.get("arraysize") != ("*" if kind == "char" else None)
        ):
            raise IntegrityError(f"Schema mismatch for {key}")
    streams = table.findall("DATA/BINARY2/STREAM")
    if (
        len(streams) != 1
        or len(table.findall("DATA")) != 1
        or len(table.find("DATA")) != 1
        or len(table.find("DATA/BINARY2")) != 1
        or streams[0].attrib != {"encoding": "base64"}
        or len(streams[0])
    ):
        raise IntegrityError("Expected one inline BINARY2 stream")
    return table.get("nrows"), base64.b64decode(
        "".join((streams[0].text or "").split()), validate=True
    )


def decode(body, shell, start, stop):
    """Decode big-endian BINARY2 into ID-sorted little-endian records."""
    try:
        live = "stripe" in shell
        declared, raw = _stream(
            body, query_text=query(shell, start, stop) if live else None
        )
        records = []
        pos = 0
        while pos < len(raw):
            bitmap, *values = _FIXED.unpack_from(raw, pos)
            pos += _FIXED.size
            if bitmap & 127:
                raise IntegrityError("Nonzero mask padding")
            null = sum(1 << i for i in range(9) if bitmap & (0x8000 >> i))
            for i in range(4, 7):
                if null & (1 << i):
                    values[i] = math.nan
            for i, names in enumerate(_ORIGINS):
                size = struct.unpack_from(">I", raw, pos)[0]
                pos += 4
                if size > 128 or size > len(raw) - pos:
                    raise IntegrityError("Invalid origin length")
                text = raw[pos : pos + size]
                pos += size
                values.append(
                    0
                    if null & (128 << i)
                    else names.index(text.decode("ascii")) + 1
                )
            if live and records and records[-1][0] >= values[0]:
                raise IntegrityError("Unordered archive rows")
            records.append((values[0], ROW.pack(*values, null)))
            if len(records) >= MAXREC:
                raise Overflow
    except (ET.ParseError, ValueError, struct.error, LookupError) as error:
        raise IntegrityError("Malformed BINARY2 response") from error
    if declared is not None and declared != str(len(records)):
        raise IntegrityError("Inconsistent declared row count")
    data = b"".join(row for _, row in sorted(records))
    validate(data, shell, start, stop)
    return data
