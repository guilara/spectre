# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline Gaia DR4 visualization masks for verified catalogues."""

import argparse
import hashlib
import struct
import subprocess
from contextlib import nullcontext
from pathlib import Path

import numpy as np

from .Acquisition import _json, _path, _read, _write, canonical, digest, lease
from .Gaia import IntegrityError

POLICY = "LMC-3c1a-ABC-1"
FIELD = (81.28, -69.78, 12.0)
CUT = {"Original": 0, "Conservative": 4, "HighContrast": 12}
BASE = np.dtype(
    [
        ("id", "<i8"),
        ("ra", "<f8"),
        ("dec", "<f8"),
        ("mag", "<f4"),
        ("rest", "V28"),
    ]
)
# MSB-first BINARY2 null mask followed by eleven DR4 fields.
CORRECTED = np.dtype(
    [
        ("null", ">u2"),
        ("id", ">i8"),
        ("p", ">f8"),
        ("ep", ">f4"),
        ("x", ">f8"),
        ("y", ">f8"),
        ("sx", ">f4"),
        ("sy", ">f4"),
        ("rho", ">f4"),
        ("ruwe", ">f4"),
        ("params", ">i2"),
        ("bad", "S1"),
    ]
)
RAW = np.dtype(CORRECTED.descr + [("bias", ">f8")])
SCHEMA = {"archive-corrected": CORRECTED, "raw-with-bias": RAW}
# Sorted, exact LE (id,ra,dec,Gmag) bytes and sorted corrected rows.
REFERENCE = dict(
    policy=POLICY,
    field=FIELD,
    limit=20.5,
    count=19474958,
    population=(
        "f066f3f7498dca5c96f5421366e41ebc15c2bb01e95dba828cae79e97bdbf7dc"
    ),
    astrometry=(
        "b29aa231c29a7a704c0c97331806ca2b0129e8f12afa95d56def61a8f567fb0c"
    ),
    center=[1.8923113948869719, 0.35960035870003815],
    variance=[0.05261597700890757, 0.04708963061064596],
)
PROFILE = digest(canonical(REFERENCE))


def reserved(ids):
    """Frozen SplitMix64 holdout. Arithmetic wraps modulo 2**64."""
    z = ids.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> 27)) * np.uint64(0x94D049BB133111EB)
    return (z ^ (z >> 31)) % 5 == 0


def project(ra, dec, x, y, s, t, rho):
    """Project starred east and north motion and covariance to LMC axes."""
    u = np.radians(ra - FIELD[0])
    v, v0 = np.radians(dec), np.radians(FIELD[1])
    a, b = np.cos(u), -np.sin(u) * np.sin(v)
    c = np.sin(v0) * np.sin(u)
    d = np.sin(v0) * np.sin(v) * a + np.cos(v0) * np.cos(v)
    h = rho * s * t
    return np.column_stack(
        (
            a * x + b * y,
            c * x + d * y,
            (a * s) ** 2 + (b * t) ** 2 + 2 * a * b * h,
            (c * s) ** 2 + (d * t) ** 2 + 2 * c * d * h,
            a * c * s * s + b * d * t * t + (a * d + b * c) * h,
        )
    )


def radius(ra, dec):
    """Angular radius in degrees on the front tangent hemisphere."""
    u = np.radians(ra - FIELD[0])
    v, v0 = np.radians(dec), np.radians(FIELD[1])
    z = np.sin(v0) * np.sin(v) + np.cos(v0) * np.cos(v) * np.cos(u)
    if not np.all(z > 0):
        raise IntegrityError("Outside LMC hemisphere")
    e = np.cos(v) * np.sin(u) / z
    n = (np.cos(v0) * np.sin(v) - np.sin(v0) * np.cos(v) * np.cos(u)) / z
    return np.degrees(np.arctan(np.hypot(e, n)))


def join(rows, records):
    """Match one rank interval, preserving exact integer identifiers."""
    if records.dtype not in (RAW, CORRECTED) or rows.dtype != BASE:
        raise IntegrityError("Unsupported row schema")
    ordered = records
    if not np.array_equal(rows["id"], records["id"]):
        ordered = records[records["id"].argsort()]
    if (
        not np.array_equal(rows["id"], ordered["id"])
        or np.any(np.diff(rows["id"]) <= 0)
        or np.any(ordered["null"] & 0x8000)
    ):
        raise IntegrityError("Missing, foreign, duplicate or null ID")
    return ordered


def evidence(rows, records):
    """Return usability bits, parallax rejection and projected moments."""
    a = join(rows, records)
    null = a["null"]
    if not np.isin(a["bad"], [b"T", b"1", b"F", b"0", b"?", b" ", b""]).all():
        raise IntegrityError("Invalid reliability flag")
    p, ep, x, y, s, t, r, rw = (
        a[k].astype(float)
        for k in ("p", "ep", "x", "y", "sx", "sy", "rho", "ruwe")
    )
    params = a["params"]
    ok = (
        ((null & 192) == 0)
        & np.isfinite(rw)
        & (rw <= 1.4)
        & (~np.isin(a["bad"], [b"T", b"1"]) | ((null & 32) != 0))
    )
    with np.errstate(invalid="ignore", over="ignore"):
        if a.dtype == RAW:
            p = np.where(null & 16, np.nan, p - a["bias"])
        pu = (
            ok
            & ((null & 0x6000) == 0)
            & ((params & 7) == 7)
            & np.isfinite(p)
            & np.isfinite(ep)
            & (ep > 0)
        )
        m = project(rows["ra"], rows["dec"], x, y, s, t, r)
        mu = (
            ok
            & ((null & 0x1F00) == 0)
            & ((params & 27) == 27)
            & (s > 0)
            & (t > 0)
            & (abs(r) < 1)
            & np.isfinite(m).all(1)
            & (m[:, 2] > 0)
            & (m[:, 2] * m[:, 3] > m[:, 4] ** 2)
        )
        # Keep this addition order at the strict floating-point boundary.
        reject = pu & (p > 0.2 + 5 * np.hypot(ep, 0.05))
    return (pu.astype("u1") + 2 * mu.astype("u1") + 4 * reject.astype("u1")), m


def distance(m, center, variance):
    """Squared distance via triangular solve with total covariance."""
    a, b = (m[:, 2:4] + variance).T
    dx, dy = (m[:, :2] - center).T
    l = np.sqrt(a)
    u = dx / l
    c = m[:, 4] / l
    if not np.all(b > c * c):
        raise IntegrityError("Invalid total covariance")
    result = u * u + (dy - c * u) ** 2 / (b - c * c)
    if not np.isfinite(result).all():
        raise IntegrityError("Nonfinite motion distance")
    return result


def classify(rows, records, selection):
    """Low bits encode usable tests. Bits 2 and 3 encode rejections."""
    if selection == "Original":
        return np.zeros(len(rows), "u1")
    if selection not in CUT or records is None:
        raise IntegrityError("Unknown selection or missing supplement")
    if not np.all(
        (radius(rows["ra"], rows["dec"]) <= 12 + 1.0e-10) & (rows["mag"] < 20.5)
    ):
        raise IntegrityError("Outside LMC profile")
    flags, m = evidence(rows, records)
    if selection == "HighContrast":
        use = (flags & 2) != 0
        d = distance(m[use], REFERENCE["center"], REFERENCE["variance"])
        flags[use] |= (d > 25).astype("u1") * 8
    return flags


def statistics(train, held):
    if not len(train) or not len(held):
        raise IntegrityError("Incomplete calibration split")
    center = np.median(train[:, :2], axis=0)
    scale = 1.4826 * np.median(abs(train[:, :2] - center), axis=0)
    raw = scale**2 - np.median(train[:, 2:4], axis=0)
    var = np.maximum(0.01, raw)
    shift = np.median(held[:, :2], axis=0) - center
    frac = np.mean(distance(held, center, var) <= 9)
    return dict(
        train=len(train),
        held=len(held),
        center=center.tolist(),
        variance=var.tolist(),
        raw=raw.tolist(),
        shift=shift.tolist(),
        held_inside3=float(frac),
        provisional=bool(
            len(train) < 1000
            or len(held) < 200
            or (raw <= 0.01).any()
            or (abs(shift) > 0.1).any()
            or frac < 0.7
        ),
    )


def eligible_reference(flags, separation, magnitude):
    """Both tests usable and parallax retained, before motion cuts."""
    return (flags == 3) & (separation <= 3) & (magnitude < 19)


def refit(batches):
    """Audit the pinned full field only. Never derive a profile from a crop."""
    population = hashlib.sha256()
    astro = hashlib.sha256()
    train, held = [], []
    count = eligible = 0
    for rows, records in batches:
        if records.dtype != CORRECTED:
            raise IntegrityError("Refit requires corrected archive rows")
        count += len(rows)
        population.update(rows.view("V28").reshape(-1, 2)[:, 0].tobytes())
        astro.update(join(rows, records).tobytes())
        flags, m = evidence(rows, records)
        central = eligible_reference(
            flags, radius(rows["ra"], rows["dec"]), rows["mag"]
        )
        eligible += int(central.sum())
        if eligible > 2500000 or count > REFERENCE["count"]:
            raise IntegrityError("Unexpected reference population")
        hold = reserved(rows["id"])
        train.append(m[central & ~hold])
        held.append(m[central & hold])
    if (
        count != REFERENCE["count"]
        or population.hexdigest() != REFERENCE["population"]
        or astro.hexdigest() != REFERENCE["astrometry"]
    ):
        raise IntegrityError("Refit requires exact full LMC support")
    return statistics(np.concatenate(train), np.concatenate(held))


def descriptor(pin, correction, parts, profile=None):
    """Metadata for consecutively numbered rank intervals in the supplement."""
    if correction not in SCHEMA:
        raise IntegrityError("Ambiguous correction")
    return dict(
        format="Astrometry1",
        table="gaiadr4.gaia_source",
        epoch="J2017.5 TCB",
        units="mas,mas/yr",
        base=pin,
        correction=correction,
        parts=parts,
        profile=profile,
    )


def supplement(directory, expected, pin, count, selection):
    data = _read(directory / "manifest.json")
    if digest(data) != expected:
        raise IntegrityError("Wrong supplement pin")
    obj = _json(data)
    parts = obj.get("parts")
    profile = obj.get("profile")
    correction = obj.get("correction")
    if (
        not isinstance(parts, list)
        or not isinstance(correction, str)
        or profile not in (None, PROFILE)
        or (selection == "HighContrast" and profile != PROFILE)
        or canonical(descriptor(pin, correction, parts, profile)) != data
    ):
        raise IntegrityError("Incompatible supplement or calibration")
    total = 0
    for part in parts:
        if (
            not isinstance(part, list)
            or len(part) != 2
            or type(part[0]) is not int
            or not 0 < part[0] <= 65536
            or not isinstance(part[1], str)
        ):
            raise IntegrityError("Invalid rank interval")
        total += part[0]
    if total != count:
        raise IntegrityError("Incomplete coverage")
    return SCHEMA[correction], parts


def batches(base, count, directory, source):
    """Stream sorted rank intervals. No catalogue-sized join index."""
    if source is None:
        parts = ((min(65536, count - i), None) for i in range(0, count, 65536))
    else:
        dtype, parts = source
    with (base / "rows").open("rb") as stream:
        for i, (n, checksum) in enumerate(parts):
            rows = np.fromfile(stream, BASE, n)
            if len(rows) != n:
                raise IntegrityError("Short base")
            records = None
            if source is not None:
                data = _read(directory / f"{i}.bin")
                if digest(data) != checksum or len(data) != n * dtype.itemsize:
                    raise IntegrityError("Damaged astrometry")
                records = join(rows, np.frombuffer(data, dtype))
            yield rows, records
        if stream.read(1):
            raise IntegrityError("Unexpected base tail")


def prepare(
    base,
    pin,
    native,
    selection,
    action,
    output=None,
    directory=None,
    supplement_pin=None,
    block=32768,
    verify=None,
):
    """Validate, refit, create/resume or fully recompute a pinned mask."""
    if (
        action not in ("validate", "create", "verify", "refit")
        or selection not in CUT
        or not 1 <= block <= 65536
    ):
        raise ValueError("Invalid foreground request")
    subprocess.run([native, base, pin], check=True)
    header = _read(base / "manifest")
    if digest(header) != pin or header[:8] != b"GSC10LE!":
        raise IntegrityError("Base identity")
    count, _, shells, _, length, ra, dec, r = struct.unpack_from(
        "<5Q3d", header, 8
    )
    source = None
    if selection != "Original":
        if directory is None or supplement_pin is None:
            raise IntegrityError("Filtered products require astrometry")
        limit = struct.unpack_from(
            "<d", header, 200 + length + 16 * (shells - 1)
        )[0]
        if radius(ra, dec) + r > 12 + 1.0e-10 or limit > 20.5:
            raise IntegrityError("Unsupported LMC footprint or depth")
        source = supplement(directory, supplement_pin, pin, count, selection)
    elif directory is not None or supplement_pin is not None:
        raise ValueError("Original takes no supplement")
    inputs = batches(base, count, directory, source)
    if action == "refit":
        if (
            selection != "HighContrast"
            or (ra, dec, r) != FIELD
            or limit != 20.5
        ):
            raise IntegrityError("Refit requires the full LMC field")
        return refit(inputs)
    if (action == "verify") != (verify is not None):
        raise ValueError("Verification requires a saved mask pin")
    if action == "validate":
        output = None
    elif output is None or output.resolve() in (
        base.resolve(),
        directory and directory.resolve(),
    ):
        raise ValueError("Supply a separate mask directory")
    else:
        output = output.resolve()
    plan = dict(
        format="Foreground1",
        policy=POLICY,
        base=pin,
        count=count,
        selection=selection,
        supplement=supplement_pin,
        block=block,
        calibration=PROFILE if selection == "HighContrast" else None,
    )
    if action == "create":
        output.mkdir(exist_ok=True)
    with lease(output) if action == "create" else nullcontext():
        return publish(inputs, plan, output, verify)


def publish(inputs, plan, output, verify):
    """Replay and compare immutable chunks, publishing the root last."""
    seal = _path(output, "manifest.json") if output else None
    create = output is not None and verify is None and not seal.exists()

    def artifact(name, data):
        if output is None:
            return
        path = _path(output, name)
        if create:
            _write(path, data)
        elif _read(path) != data:
            raise IntegrityError("Conflicting mask artifact")

    artifact("plan.json", canonical(plan))
    ids = hashlib.sha256()
    payload = hashlib.sha256()
    selection = plan["selection"]
    total = kept = unknown = 0
    block = plan["block"]
    pending = bytearray()
    for rows, records in inputs:
        ids.update(rows["id"].tobytes())
        for start in range(0, len(rows), block):
            part = slice(start, start + block)
            flags = classify(
                rows[part],
                None if records is None else records[part],
                selection,
            )
            kept += int(np.count_nonzero((flags & CUT[selection]) == 0))
            unknown += int(np.count_nonzero((flags & 3) == 0))
            payload.update(flags)
            pending.extend(flags.tobytes())
            if len(pending) >= block:
                artifact(f"{total}.mask", bytes(pending[:block]))
                del pending[:block]
                total += block
    if pending:
        artifact(f"{total}.mask", bytes(pending))
    if total + len(pending) != plan["count"]:
        raise IntegrityError("Incomplete mask")
    root = dict(
        plan=digest(canonical(plan)),
        ids=ids.hexdigest(),
        payload=payload.hexdigest(),
        kept=kept,
        neither=unknown if selection != "Original" else None,
    )
    data = canonical(root)
    if verify is not None and digest(data) != verify:
        raise IntegrityError("Wrong mask pin")
    artifact("manifest.json", data)
    return dict(root, pin=digest(data))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["validate", "create", "verify", "refit"]
    )
    parser.add_argument("selection", choices=CUT)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--pin", required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--supplement", dest="directory", type=Path)
    parser.add_argument("--supplement-pin")
    parser.add_argument("--block", type=int, default=32768)
    parser.add_argument("--verify")
    print(canonical(prepare(**vars(parser.parse_args()))).decode())


if __name__ == "__main__":
    main()
