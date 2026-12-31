# Distributed under the MIT License.
# See LICENSE.txt for details.

"""One-frame private v2 writer and independent witness comparison."""

import hashlib
import math
import os
import struct
from pathlib import Path

import h5py
import numpy as np

TRACE = "SPECTRE_TEST_SCREEN_TRACE" in os.environ
FRAME = 9007199254741009
DECISION = 7472744181132831228
MASK = (1 << 64) - 1


def check(ok):
    if not ok:
        raise ValueError("Incomplete owner comparison")


def hash_bytes(data):
    h = 14695981039346656037
    for b in data:
        h = ((h ^ b) * 1099511628211) & MASK
    return h


def real(word):
    x = struct.unpack("<d", struct.pack("<Q", word))[0]
    check(math.isfinite(x))
    return x


def words(items):
    return struct.pack("<" + "Q" * len(items), *items)


def expected(lines, selected):
    source = iter(lines)

    def line():
        parts = next(source).split()
        return parts[0], list(map(int, parts[1:]))

    def block(label, n):
        tag, data = line()
        check(tag == label and len(data) == n)
        if TRACE:
            print(tag, *map(real, data))
        return words(data)

    def sample(center):
        tag, data = line()
        frame, key, reason, stop, vis, evidence, attempts = data
        check(tag == "sample" and frame == FRAME)
        check(key == (0 if center else selected))
        check(
            (reason, stop, vis, evidence, attempts)
            == (int(not center), 0, 0, 0, 1)
        )
        if TRACE:
            print("center" if center else "direct", data)
        pair = b""
        flags = stop << 8 | vis << 16 | evidence << 24
        for i, name in enumerate(("event", "safe")):
            tag, values = line()
            if TRACE:
                print(name, tag, *map(real, values))
            if tag == "absent":
                check(i == 1 and not values)
                pair += bytes(64)
            else:
                check(tag == "present" and len(values) == 8)
                flags |= 1 << i
                pair += words(values)
        row = words([frame, key])
        if center:
            row += block("column", 7) + block("column", 7)
            row += words([1 | reason << 8])
        else:
            check(line() == ("unavailable", []))
            if TRACE:
                print("direct Beam unavailable")
        tag, fields = line()
        check(tag == "compact" and fields[0] == (0 if center else key + 1))
        check(len(fields) == (22 if center else 6))
        return row + pair + words([flags])

    centers = sample(True)
    digits = {}
    for _ in range(8):
        tag, data = line()
        q, chosen, boundary, sigma, mix, stretch, influence = data
        check(tag == "score" and q in range(8) and q not in digits)
        check(chosen == (q == selected) and real(influence) > 0)
        cls = 0 if boundary else 1 if sigma else 2
        a = mix if boundary else stretch if sigma else 0
        a = a if real(a) else 0
        digits[q] = struct.pack(">BQQQ7x", cls, MASK ^ a, MASK ^ influence, q)
        if TRACE:
            print("priority", q, chosen, digits[q].hex())
    check(min(digits, key=digits.get) == selected)
    priorities = b"".join(words([FRAME, q]) + digits[q] for q in range(8))
    direct = sample(False)
    check(next(source, None) is None)
    return dict(Centers=centers, Priorities=priorities, Direct=direct)


def image(root, selected):
    with h5py.File(root / "frame.h5", "r") as f:
        attrs = f["Provenance"].attrs
        check((int(attrs["ImageMajor"]), int(attrs["ImageMinor"])) == (2, 0))
        check(int(f["Image"].attrs["Frame"]) == FRAME)
        check(bytes(f["Sampling/Choices"][:]) == bytes([1 << selected]))
        manifest = int(attrs["ManifestChecksum"])
    with h5py.File(root / "attempt-1/pack-0.h5", "r") as f:
        arrays = tuple(
            f[k][:].tobytes()
            for k in ("Means", "Omega", "Unknown", "Assessment", "Causes")
        )
    return manifest, arrays


def main():
    before, after = Path("witness").read_text().split("\nreplay\n")
    lines = before.splitlines()
    check(
        [s for s in lines if s.split()[0] in ("compact", "score", "image")]
        == after.splitlines()
    )
    tag, identity, pixels, selected = lines[-1].split()
    selected = int(selected)
    check(tag == "image" and selected in range(8))
    rows = expected(lines[1:-1], selected)
    proof = image(Path("image"), selected)
    check(proof == image(Path("off"), selected))
    print(
        "replay exact",
        selected,
        identity,
        pixels,
        proof[0],
        hashlib.sha256(b"".join(proof[1])).hexdigest(),
    )
    seal = [
        0x4D4F434B32410001,
        2,
        FRAME,
        DECISION,
        7,
        1,
        8,
        1,
        int(identity),
        int(pixels),
        proof[0],
    ]
    seal.extend(map(hash_bytes, rows.values()))
    paths = [
        ["row-1-0"],
        [f"row-2-{q}" for q in range(8)],
        [f"row-3-{selected}"],
    ]
    check(
        set(Path().glob("row-*")) == {Path(x) for group in paths for x in group}
    )
    with h5py.File("candidate", "x") as f:
        for name, group in zip(rows, paths):
            raw = b"".join(Path(x).read_bytes() for x in group)
            check(len(raw) == len(rows[name]))
            f[name] = np.frombuffer(raw, dtype="u1")
        f["Seal"] = np.array(seal, dtype="<u8")

    def verify(path):
        check(image(Path("image"), selected) == proof)
        with h5py.File(path, "r") as f:
            check(set(f) == set(rows) | {"Seal"})
            check(
                f["Seal"].dtype.str == "<u8" and f["Seal"][:].tolist() == seal
            )
            for name, raw in rows.items():
                d = f[name]
                check(d.shape == (len(raw),) and d.dtype.str == "|u1")
                check(d[:].tobytes() == raw)

    verify("candidate")
    for bad, offset in (("wrong-key", 8), ("stale-frame", 0)):
        with h5py.File("candidate", "r") as src, h5py.File(bad, "x") as dst:
            for k in src:
                src.copy(k, dst)
            dst["Direct"][offset] ^= 1
        try:
            verify(bad)
        except ValueError:
            print("rejected", bad)
        else:
            raise ValueError("Accepted corruption")
    verify("candidate")
    os.link("candidate", "published")
    verify("published")
    print("Verified the companion seal and all three streams")


if __name__ == "__main__":
    main()
