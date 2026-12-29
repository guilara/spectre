# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent packed truth and synthetic RA-stripe controls."""

import hashlib
import json
import math
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from spectre.IO.StarCatalog import Gaia

QUERIES = [
    (0, 0, 180),
    (0, 0, 90),
    (0, 90, 0),
    (41, -90, 0),
    (0, 0, 1),
    (0, 0, math.nextafter(1.0, 0.0)),
    (0, 0, math.nextafter(1.0, 2.0)),
    (0, 0, 1e-14),
    (180, 0, 0),
    (13.1, 42.3, 0),
    (0, 0, 120),
    (7, 30, 1e-10),
    (0, 0, 0),
]


def require(ok):
    if not ok:
        raise RuntimeError("Catalogue regression")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compact(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def receipt(
    folder,
    rows,
    radius=180.0,
    revision="fixture-1",
    center=(0.0, 0.0),
    limit=20.0,
):
    folder.mkdir()
    items = []
    plan = []
    for lo, hi in [(None, 18.0), (18.0, 19.0), (19.0, limit)]:
        shell = dict(
            schema=Gaia.SCHEMA, cone=[*center, radius], magnitudes=[lo, hi]
        )
        plan.append(shell)
        group = [
            (key, raw)
            for key, mag, raw in rows
            if mag < hi and (lo is None or mag >= lo)
        ]
        ids = [str(k) for k, _ in group]
        body = compact(
            dict(
                revision=revision,
                shell=shell,
                count=len(ids),
                ids=ids,
                epochs=[2017.5, 2017.5] if ids else [None, None],
                rows={str(k): sha(r) for k, r in group},
                sha256=sha(b"".join(r for _, r in group)),
            )
        )
        (
            folder / (sha(compact([revision, shell, "control"])) + ".control")
        ).write_bytes(body)
        leaves = []

        def visit(start, stop, part):
            descriptor = dict(
                control=sha(body),
                first=str(start),
                stop=str(stop),
                query=Gaia.query(shell, start, stop),
            )
            key = sha(compact(descriptor))
            if len(part) > 1024:
                (folder / (key + ".split")).write_bytes(compact(descriptor))
                mid = len(part) // 2
                pivot = part[mid][0]
                visit(start, pivot, part[:mid])
                visit(pivot, stop, part[mid:])
                return
            data = b"".join(raw for _, raw in part)
            seal = compact(dict(descriptor, rows=len(part), sha256=sha(data)))
            (folder / (key + ".rows")).write_bytes(data)
            (folder / (key + ".json")).write_bytes(seal)
            leaves.append(dict(key=key, receipt=sha(seal)))

        visit(0, Gaia.END_ID, group)
        items.append(dict(shell=shell, control=sha(body), leaves=leaves))
    payload = compact(
        dict(
            version=1,
            scope="base-observations",
            revision=revision,
            count=len(rows),
            ids=sha(compact([str(k) for k, _, _ in rows])),
            shells=items,
        )
    )
    path = folder / (sha(compact(plan)) + ".json")
    path.write_bytes(payload)
    return path, folder, sha(payload)


def fixture(root, n, p, duplicate=False):
    groups = [[] for _ in range(p)]
    truth = bytearray()
    special = [
        (90.0, 30.0),
        (359.0, 0.0),
        (1.0, 0.0),
        (0.0, 90.0),
        (180.0, -90.0),
        (180.0, 0.0),
        (0.0, 0.0),
        (0.0, 0.0),
        (7.0, 30.0),
    ]
    for i in range(n):
        ra, dec = (
            special[i]
            if i < len(special)
            else ((i * 137 % 36000) / 100.0, (i * 179 // n) - 89.0)
        )
        key = 9007199254740993 + i
        if duplicate and i == n - 1:
            key = 9007199254740993
            ra = 359.0
        mag = 17.0 + i % 2
        raw = struct.pack(
            "<qddfdddBBH",
            key,
            ra,
            dec,
            mag,
            -0.0,
            math.nan if i % 3 else -3.0,
            float(i),
            7,
            0 if i % 2 else 3,
            (32 if i % 3 else 0) + (256 if i % 2 else 0),
        )
        groups[int(ra * p // 360)].append((key, mag, raw))
        truth.extend(raw)
    stripes = [
        (360 * i / p, 360 * (i + 1) / p, *receipt(root / str(i), sorted(group)))
        for i, group in enumerate(groups)
    ]
    return stripes, truth


def write_plan(path, stripes):
    path.write_text(
        str(len(stripes))
        + "\n"
        + "".join(
            f'{lo} {hi} "{receipt}" "{cache}" {pin}\n'
            for lo, hi, receipt, cache, pin in stripes
        )
    )
    return path


def invoke(exe, *args, queries=(), error=None):
    result = subprocess.run(
        [exe, *map(str, args)],
        text=True,
        capture_output=True,
        input="".join(f"{x} {y} {r}\n" for x, y, r in queries),
    )
    if error is None:
        if result.returncode:
            raise RuntimeError(result.stderr)
    else:
        require(result.returncode == 1 and error in result.stderr)
        print("rejected", result.stderr.strip())
    return result.stdout.splitlines()


def corruption(exe, root, pin):
    seal = root / "manifest"
    original = seal.read_bytes()
    invoke(exe, "open", root, "0" * 64, error="identity")
    for data in [original[:8], original + bytes(75000)]:
        seal.write_bytes(data)
        invoke(
            exe,
            "open",
            root,
            sha(data),
            error="Short field" if len(data) == 8 else "manifest",
        )
    for offset, val, error in [
        (0, 0, "identity"),
        (8, 2**64 - 1, "dimensions"),
        (16, 0, "dimensions"),
        (64, 181, "cone"),
        (64, 0, "Empty footprint"),
        (200, 47, "revision"),
        (257 + 9 * 72, 359, "Missing stripe"),
        (209, -101, "Shell order"),
        (217, 0, "totals"),
        (257, 0, "Stripe"),
    ]:
        changed = bytearray(original)
        struct.pack_into(
            "<d" if offset in (64, 209, 257, 257 + 9 * 72) else "<Q",
            changed,
            offset,
            val,
        )
        seal.write_bytes(changed)
        invoke(exe, "open", root, sha(changed), error=error)
    for name, offset, value, start, error in [
        ("index", 0, b"\xff" * 8, 136, "Index"),
        ("index", 8, struct.pack("<d", 89.0), 136, "Index"),
        (
            "rows",
            56,
            (9007199254740993).to_bytes(8, "little"),
            72,
            "ID order",
        ),
        ("rows", 54, b"\x01", 72, "mask"),
    ]:
        path = root / name
        data = path.read_bytes()
        bad = data[:offset] + value + data[offset + len(value) :]
        path.write_bytes(bad)
        changed = original[:start] + sha(bad).encode() + original[start + 64 :]
        seal.write_bytes(changed)
        invoke(exe, "open", root, sha(changed), error=error)
        path.write_bytes(data)
    seal.write_bytes(original)
    path = root / "rows"
    data = path.read_bytes()
    for bad, error in [
        (data[:-1], "length"),
        (data + b"x", "length"),
        (data[:28] + b"\x01" + data[29:], "digest"),
    ]:
        path.write_bytes(bad)
        invoke(exe, "open", root, pin, error=error)
    path.write_bytes(data)
    seal.rename(root / "pending")
    invoke(exe, "open", root, pin, error="manifest")
    (root / "pending").rename(seal)


def run(exe, root):
    stripes, truth = fixture(root, 34000, 10)
    plan = write_plan(root / "plan", stripes)
    base = root / "base"
    pin = invoke(exe, "build", base, plan, 10, 17, 2)[0].split()[0]
    require((base / "rows").read_bytes() == truth)
    invoke(exe, "open", base, pin, plan, queries=QUERIES)
    result = invoke(exe, "open", base, pin, queries=QUERIES)[1:]
    require(
        int(result[0].split()[4]) == 34000 and int(result[1].split()[5]) >= 1
    )
    require(int(result[9].split()[4]) == 0 and int(result[2].split()[1]) < 2000)
    corruption(exe, base, pin)
    invoke(exe, "build", base, plan, 10, 17, 2, error="exists")
    write_plan(plan, stripes[::-1])
    for block, fan in [(17, 4), (256, 3)]:
        out = root / f"copy{block}"
        other = invoke(exe, "build", out, plan, 10, block, fan)[0].split()[0]
        require((other == pin) == (block == 17))
        require((out / "rows").read_bytes() == truth)
        invoke(exe, "open", out, other, plan, queries=QUERIES)
    for i, (count, b, f, error) in enumerate(
        [
            (9, 1, 2, "plan"),
            (10, 0, 2, "plan"),
            (10, 32769, 2, "plan"),
            (10, 1, 1, "plan"),
            (10, 1, 33, "plan"),
        ]
    ):
        invoke(
            exe, "build", root / f"invalid{i}", plan, count, b, f, error=error
        )
    for i, (lo, hi, error) in enumerate(
        [(1, 36, "Gap"), (0, 37, "overlap"), (0, 0, "limits")]
    ):
        write_plan(plan, [(lo, hi, *stripes[0][2:]), *stripes[1:]])
        invoke(exe, "build", root / f"bad{i}", plan, 10, 1, 2, error=error)
    broken = root / "broken"
    for i, (plan_rows, reason) in enumerate(
        [
            (stripes[:-1], "Incomplete coverage"),
            ([(0, 360, *stripes[0][2:-1], "abc")], "pin length"),
            ([(0, 36, *stripes[1][2:]), *stripes[1:]], "Wrong stripe"),
            (
                [
                    stripes[0],
                    (36, 360, *receipt(root / "other", [], revision="other")),
                ],
                "Mixed plans",
            ),
        ]
    ):
        write_plan(plan, plan_rows)
        invoke(
            exe,
            "build",
            root / f"reject{i}",
            plan,
            len(plan_rows),
            1,
            2,
            error=reason,
        )
    small = root / "small"
    small.mkdir()
    one, raw = fixture(small, 9, 1)
    write_plan(plan, one)
    key = invoke(exe, "build", root / "tiny", plan, 1, 1, 2)[0].split()[0]
    require((root / "tiny" / "rows").read_bytes() == raw)
    invoke(exe, "open", root / "tiny", key, plan, queries=QUERIES)
    got = invoke(exe, "open", root / "tiny", key, queries=QUERIES)
    require(got[2].split()[5] == "1" and got[-1].split()[4] == "2")
    write_plan(plan, [*stripes[:-1], (*stripes[-1][:-1], "0" * 64)])
    invoke(exe, "build", broken, plan, 10, 17, 2, error="digest")
    invoke(exe, "open", broken, pin, error="manifest")
    write_plan(plan, stripes)
    require(
        invoke(exe, "build", root / "retry", plan, 10, 17, 2)[0].split()[0]
        == pin
    )
    dup = root / "dup"
    dup.mkdir()
    write_plan(plan, fixture(dup, 3000, 10, True)[0])
    invoke(
        exe,
        "build",
        root / "duplicate",
        plan,
        10,
        17,
        2,
        error="Duplicate global",
    )
    write_plan(plan, [(0, 360, *receipt(root / "empty", [], 2.0))])
    empty = root / "zero"
    key = invoke(exe, "build", empty, plan, 1, 1, 2)[0].split()[0]
    output = invoke(exe, "open", empty, key, queries=QUERIES)
    require(output[1].split()[1:] == ["0", "0", "0", "0", "0", "1"])
    invoke(exe, "open", empty, key, queries=[(360, 0, 1)], error="cone")
    print("verified 34000 rows, 3 layouts, empty and rejected fixtures")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        run(sys.argv[1], Path(directory))
