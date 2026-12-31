# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline unity fits for verified native Gaia DR4 catalogues."""

import argparse
import hashlib
import math
import struct
import subprocess
import zlib
from pathlib import Path

from .Acquisition import _path, _read, _write, canonical, digest, lease
from .Gaia import IntegrityError

D1 = {
    "model": "D1-CK04-F19-v1.3",
    "response": (
        "a13e641eadd7353e58e4d47cdb4b76cfb15b10a25691f5cf1a14e081b2f62967"
    ),
    "shape": "6f2d8169d267c5ca6df2d098b7615477e59de5da20f4c8adbe4c55f201312b73",
    "config": (
        "fc29efb70604d64ea73decd401a4a3a38ba13b6bd233d3953e6fde08894911dd"
    ),
}
RECIPE = digest(b"GaiaDR4-D1-unity-equal-log-v2.1")
RECORD = struct.Struct("<fHBBHhI")


def synthetic_grid():
    """Two identical test templates with deliberate exact ties."""
    grid = (
        b"".join(struct.pack("<3d", 0, j / 10, -j / 10) for j in range(31)) * 2
    )
    return (
        dict(model="synthetic-1", response=digest(grid), shape=digest(grid)),
        grid,
    )


def bundle(directory, synthetic=False):
    """Write a canonical descriptor. Only the test grid is generated."""
    directory.mkdir(exist_ok=True)
    spec = D1
    if synthetic:
        spec, grid = synthetic_grid()
        _write(directory / "response", grid)
    _write(directory / "calibration.json", canonical(spec))


def calibration(directory):
    description = _read(directory / "calibration.json")
    path = directory / "response"
    if description == canonical(D1):
        # The whole-file pin also fixes the exact shift nodes and support.
        if path.stat().st_size != 36831400:
            raise IntegrityError("Invalid response length")
        with path.open("rb") as source:
            header = source.read(176)
            shape = source.read(8 * 31 + 24 * 59024)
            response = hashlib.sha256(header + shape)
            for part in iter(lambda: source.read(1 << 20), b""):
                response.update(part)
            if (
                struct.unpack_from("<8s6I", header)
                != (b"G3ARESP1", 176, 1, 1904, 31, 49, 4)
                or header[48:112] != D1["config"].encode()
                or digest(shape) != D1["shape"]
                or response.hexdigest() != D1["response"]
            ):
                raise IntegrityError("Incompatible D1 response")
        return D1, shape[8 * 31 :]
    spec, grid = synthetic_grid()
    if description != canonical(spec) or _read(path) != grid:
        raise IntegrityError("Unknown calibration")
    return spec, grid


def check_records(data, ids, shapes):
    if len(data) != len(ids) * 16:
        raise IntegrityError("Incomplete fits")
    for key, fields in zip(ids, RECORD.iter_unpack(data)):
        amp, shape, status, flags, rms, excess, crc = fields
        full = status in (1, 2)
        if (
            crc != zlib.crc32(key)
            or status > 4
            or (excess == -32768 and flags & 4)
            or (
                excess != -32768
                and excess != 100
                and bool(flags & 4) != (excess > 100)
            )
            or (status in (3, 4) and excess != -32768)
            or bool(flags & 128) != (status == 0)
            or (status == 4 and flags & 96 != 96)
            or (status == 3 and flags & 96 not in (32, 64))
            or (
                full
                and (
                    not math.isfinite(amp)
                    or shape >= shapes
                    or rms == 65535
                    or (rms != 100 and bool(flags & 1) != (rms > 100))
                    or flags & 96
                    or bool(flags & 2) != (shape % 31 == 30)
                    or bool(flags & 3) != (status == 2)
                    or (excess == -32768) != bool(flags & 16)
                )
            )
            or (
                not full
                and (
                    not math.isnan(amp)
                    or shape != 65535
                    or rms != 65535
                    or flags & 3
                )
            )
        ):
            raise IntegrityError("Invalid fitted record")


def prepare(
    base, pin, calibration_dir, output, native, block=1024, verify=None
):
    """Build or resume, or check a sealed product against an external pin."""
    if output.resolve() in (base.resolve(), calibration_dir.resolve()):
        raise ValueError("Use a separate product directory")
    if not 1 <= block <= 32768:
        raise ValueError("Invalid block size")
    spec, grid = calibration(calibration_dir)
    manifest = _read(base / "manifest")
    if (
        len(manifest) < 200
        or digest(manifest) != pin
        or manifest[:8] not in (b"GSC10LE!", b"GSC11LE!")
    ):
        raise IntegrityError("Wrong base or release")
    count = struct.unpack_from("<Q", manifest, 8)[0]
    if count > 33554432 or (base / "rows").stat().st_size != 56 * count:
        raise IntegrityError("Invalid row extent")
    plan = canonical(
        dict(
            format="GSCFit1",
            release="GaiaDR4",
            base=pin,
            count=count,
            block=block,
            recipe=RECIPE,
            calibration=digest(canonical(spec)),
            **spec,
        )
    )
    output = output.resolve()
    if verify is None:
        output.mkdir(exist_ok=True)
        with lease(output):
            return _process(
                base, pin, output, native, grid, plan, count, block, None
            )
    return _process(base, pin, output, native, grid, plan, count, block, verify)


def _process(base, pin, output, native, grid, plan, count, block, verify):
    seal = _path(output, "manifest.json")
    sealed = seal.exists() or verify is not None
    descriptor = _path(output, "plan.json")
    if not sealed:
        _write(descriptor, plan)
    if _read(descriptor) != plan:
        raise IntegrityError("Stale plan")
    ordered = hashlib.sha256()
    payload = hashlib.sha256()
    shapes = len(grid) // 24
    start = 0

    def accept(data, ids):
        nonlocal start
        check_records(data, ids, shapes)
        ordered.update(b"".join(ids))
        payload.update(data)
        start += len(ids)

    def checksum(data):
        return digest(plan + struct.pack("<Q", start) + data).encode()

    def read_ids(rows, n):
        raw = rows.read(n * 56)
        if len(raw) != n * 56:
            raise IntegrityError("Short row block")
        return [key for (key,) in struct.iter_unpack("8s48x", raw)]

    with (base / "rows").open("rb") as rows:
        while start < count:
            path = _path(output, f"{start}.fit")
            if not sealed and not path.exists():
                break
            n = min(block, count - start)
            chunk = _read(path)
            data = chunk[64:]
            if chunk[:64] != checksum(data):
                raise IntegrityError("Stale or damaged chunk")
            accept(data, read_ids(rows, n))
        # Always authenticate the entire catalogue, including skipped rows.
        with subprocess.Popen(
            [native, base, pin, str(shapes), str(start)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
        ) as proc:
            proc.stdin.write(grid)
            proc.stdin.close()
            while start < count:
                n = min(block, count - start)
                raw = proc.stdout.read(n * 24)
                if len(raw) != n * 24:
                    raise IntegrityError("Short native result")
                pairs = list(struct.iter_unpack("8s16s", raw))
                ids = read_ids(rows, n)
                if ids != [key for key, _ in pairs]:
                    raise IntegrityError("Row order changed")
                data = b"".join(record for _, record in pairs)
                path = _path(output, f"{start}.fit")
                chunk = checksum(data) + data
                accept(data, ids)
                _write(path, chunk)
            if proc.stdout.read(1) or proc.wait() != 0:
                raise IntegrityError("Native verification failed")
    root = canonical(
        dict(
            plan=digest(plan),
            ids=ordered.hexdigest(),
            payload=payload.hexdigest(),
        )
    )
    if not sealed:
        _write(seal, root)
    if _read(seal) != root or (verify is not None and digest(root) != verify):
        raise IntegrityError("Wrong product seal")
    return digest(root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration_dir", type=Path)
    parser.add_argument("--init", choices=("D1", "synthetic"))
    parser.add_argument("--base", type=Path)
    parser.add_argument("--pin")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--native", type=Path)
    parser.add_argument("--block", type=int, default=1024)
    parser.add_argument("--verify")
    args = vars(parser.parse_args())
    mode = args.pop("init")
    if mode:
        if any(
            args[key] is not None
            for key in ("base", "pin", "output", "native", "verify")
        ):
            parser.error("--init only creates a bundle")
        bundle(args["calibration_dir"], mode == "synthetic")
    elif all(args[key] for key in ("base", "pin", "output", "native")):
        print(prepare(**args))
    else:
        parser.error("Supply --base --pin --output --native")


if __name__ == "__main__":
    main()
