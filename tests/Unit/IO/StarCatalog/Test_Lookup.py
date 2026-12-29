# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Verify optional products in fresh processes against original row bytes."""

import json
import math
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import Test_Catalog as cat

from spectre.IO.StarCatalog import Foreground as fg
from spectre.IO.StarCatalog import Gaia
from spectre.IO.StarCatalog import Photometry as photo

ALL = (0.0, 0.0, 180.0)
CENTER = (81.28, -69.78)
CUT = {"Original": 0, "Conservative": 4, "HighContrast": 12}


def build(root, n, tools, wide=False, revision="fixture-1", widths=(7, 9)):
    _, builder, kd, fitter, verifier = tools
    rows = []
    astro = np.zeros(n, fg.CORRECTED)
    astro["ruwe"] = 1.0
    astro["ep"] = astro["sx"] = astro["sy"] = 0.125
    astro["y"] = 0.36
    astro["bad"] = b"F"
    bands = [
        (2.0, 2.0, 2.0, 0),
        (0.001, 10.0, 10.0, 0),
        (-0.0, 2.0, 1.0, 0),
        (1.0, math.nan, 1.0, 32),
        (1.0, 0.0, -1.0, 0),
        (math.nan, 1.0, 1.0, 16),
        (-2.0, 1.0, 1.0, 0),
        (3.0, 0.2, 0.2, 0),
        (1.0, math.exp(3), math.exp(-3), 0),
    ]
    for i in range(n):
        sid = 2**53 + 1 + i
        if wide:
            ra, dec = [
                (0.0, 90.0),
                (25.0, -90.0),
                (359.99, 0.0),
                (0.01, 0.0),
                (90.0, 30.0),
            ][i]
        elif i == 0:
            ra, dec = 90.0, -69.0
        elif i <= 2:
            ra, dec = CENTER
        else:
            ra, dec = 75.0 + (i * 37 % 117) / 10, -73.0 + (i * 53 % 70) / 10
        mag = -900.0 if i == 5 else 17.0
        g, b, r, null = bands[i % len(bands)]
        raw = Gaia.ROW.pack(sid, ra, dec, mag, g, b, r, 1, 1, null)
        rows.append((sid, mag, raw))
        astro["id"][i] = sid
        astro["params"][i] = 0 if i % 5 == 4 else 31
        astro["p"][i] = 2.0 if i % 5 in (0, 3) else 0.0
        astro["x"][i] = 40.0 if i % 5 in (1, 3) else 1.9
    receipt = cat.receipt(
        root / "cache",
        rows,
        180.0 if wide else 12.0,
        center=(0.0, 0.0) if wide else CENTER,
        revision=revision,
    )
    plan = cat.write_plan(root / "plan", [(0, 360, *receipt)])
    base = root / "base"
    pin = cat.invoke(builder, "build", base, plan, 1, 11, 2)[0].split()[0]
    assert (base / "rows").read_bytes() == b"".join(row[2] for row in rows)
    tree = root / "kd"
    index = cat.invoke(kd, "build", tree, base, pin)[0]
    photo.bundle(root / "cal", True)
    fits = root / "fits"
    fit_pin = photo.prepare(base, pin, root / "cal", fits, fitter, widths[0])
    sup = root / "sup"
    sup.mkdir()
    data = astro[::-1].tobytes()
    parts = []
    if n:
        (sup / "0.bin").write_bytes(data)
        parts = [[n, cat.sha(data)]]
    manifest = cat.compact(
        fg.descriptor(pin, "archive-corrected", parts, fg.PROFILE)
    )
    (sup / "manifest.json").write_bytes(manifest)
    masks = {}
    for name in CUT:
        if wide and name != "Original":
            continue
        settings = (
            {}
            if name == "Original"
            else dict(directory=sup, supplement_pin=cat.sha(manifest))
        )
        result = fg.prepare(
            base,
            pin,
            verifier,
            name,
            "create",
            root / name,
            block=widths[1],
            **settings,
        )
        masks[name] = (root / name, result["pin"], name)
    return (base, pin), (tree, index), (fits, fit_pin, "synthetic"), masks


def command(exe, base, tree=None, fits=None, mask=None):
    return [
        exe,
        *base,
        *(tree or ["-"] * 2),
        *(fits or ["-"] * 3),
        *(mask or ["-"] * 3),
    ]


def membership(ra, dec, q):
    x, y, r = q
    if q == (0.0, 0.0, 90.0) and ra == 90.0:
        return 2
    if abs(dec) == 90:
        return 0 if abs(dec - y) <= r else 1
    if r == 180:
        return 0
    if r == 0:
        return 0 if dec == y and (ra == x or abs(y) == 90) else 1
    a, b, u = map(math.radians, [dec, y, ra - x])
    angle = math.acos(
        max(
            -1.0,
            min(
                1.0,
                math.sin(a) * math.sin(b)
                + math.cos(a) * math.cos(b) * math.cos(u),
            ),
        )
    )
    return 0 if math.degrees(angle) < r else 1


def compare(
    cmd, rows, queries, fit=None, mask=None, selection="Original", wide=False
):
    output = cat.invoke(*cmd, queries=queries)
    products = []
    for directory, width, prefix in [(cmd[5], 16, 64), (cmd[8], 1, 0)]:
        if directory != "-":
            plan = json.loads((Path(directory) / "plan.json").read_bytes())
            products.append((plan["block"], width, prefix))
    if cmd[3] != "-" and products and rows and len(cmd) == 11:
        # A direct read must reproduce the entire ordered mapped stream.
        def science(lines):
            return [
                line.split()[:6] if line.startswith("end ") else line
                for line in lines
            ]

        for mode in ("read", "map"):
            other = cat.invoke(*cmd, mode, queries=queries)
            assert science(output) == science(other)
            for line in other:
                if line.startswith("end "):
                    fields = list(map(int, line.split()[1:]))
                    assert bool(fields[-2]) == (mode == "map")
                    if mode == "map":
                        assert fields[5:7] == [0, 0]
    expected = {}
    orders = []
    for index, raw in enumerate(rows):
        expected[index] = Gaia.ROW.unpack(raw)
    lines = iter(output)
    for q in queries:
        coverage = int(not wide and q in (ALL, (0.0, 0.0, 90.0)))
        hits = {i: membership(r[1], r[2], q) for i, r in expected.items()}
        seen = []
        counts = [0] * 4
        for line in lines:
            fields = line.split()
            if fields[0] == "end":
                assert list(map(int, fields[1:6])) == [coverage, *counts], line
                requested, reads, logical, maps, mapped = map(int, fields[6:])
                calls = total = chunks = rounded = 0
                for block, width, prefix in products:
                    last = None
                    for start in range(0, len(rows), block):
                        size = prefix + width * min(block, len(rows) - start)
                        chunks += 1
                        rounded += ((size + 4095) // 4096) * 4096
                    for ordinal in seen:
                        start = ordinal // block * block
                        if start != last:
                            calls += 1
                            total += prefix + width * min(
                                block, len(rows) - start
                            )
                            last = start
                assert logical == len(seen) * sum(p[1] for p in products)
                assert (requested, reads) == (
                    (0, 0) if maps else (total, calls)
                )
                assert maps == 0 or (cmd[3] != "-" and maps == chunks)
                if len(cmd) == 12:
                    assert mapped == (rounded if maps else 0)
                break
            i = int(fields[0])
            seen.append(i)
            row = expected[i]
            assert tuple(map(int, fields[1:11])) == struct.unpack(
                "<qQQIQQQBBH", rows[i]
            )
            m = int(fields[11])
            assert hits[i] == m and m in (0, 2), (q, i, row, m, hits[i])
            g = row[4]
            if row[-1] & 16:
                try:
                    g = 10 ** (0.4 * (25.623715 - row[3]))
                except OverflowError:
                    g = math.nan
                state = 1 if math.isfinite(g) else 2
            else:
                state = 0 if g > 0 else 3
            assert int(fields[12]) == state
            assert (
                math.isclose(float(fields[13]), g, rel_tol=1e-14)
                if state < 2
                else math.isnan(float(fields[13]))
            )
            flags = -1 if mask is None else mask[i]
            keep = (flags & CUT[selection]) == 0
            assert list(map(int, fields[14:16])) == [flags, keep]
            counts[m // 2] += 1
            counts[2 + m // 2] += keep
            status = None
            if fit is not None:
                packed = struct.unpack_from("<IHBBHhI", fit, i * 16)
                assert tuple(map(int, fields[19:])) == packed
                status = packed[2]
            else:
                assert len(fields) == 19
            assert list(map(int, fields[16:19])) == [
                status == 1,
                status in (1, 2),
                status == 0 and state < 2,
            ]
        else:
            raise AssertionError("Missing query summary")
        assert sorted(seen) == [i for i, m in hits.items() if m != 1]
        if cmd[3] == "-":
            assert seen == sorted(seen)
        orders.append(seen)
    assert not list(lines)
    return orders


def payload(directory, suffix, skip):
    files = sorted(directory.glob("*." + suffix), key=lambda p: int(p.stem))
    return b"".join(p.read_bytes()[skip:] for p in files)


def seal(directory, fit, plan, root, body):
    encoded = cat.compact(plan)
    (directory / "plan.json").write_bytes(encoded)
    root.update(plan=cat.sha(encoded), payload=cat.sha(body))
    width = 16 if fit else 1
    for start in range(0, len(body) // width, plan["block"]):
        chunk = body[width * start : width * (start + plan["block"])]
        if fit:
            chunk = (
                cat.sha(encoded + struct.pack("<Q", start) + chunk).encode()
                + chunk
            )
        (directory / (str(start) + (".fit" if fit else ".mask"))).write_bytes(
            chunk
        )
    data = cat.compact(root)
    (directory / "manifest.json").write_bytes(data)
    return cat.sha(data)


class TestLookup(unittest.TestCase):
    def test_rounding_and_failure(self):
        # Reseal controlled decisions exactly at the two ambiguous codes.
        with tempfile.TemporaryDirectory() as tmp:
            base, tree, fits, _ = build(Path(tmp), 19, TOOLS)
            path = fits[0]
            plan = json.loads((path / "plan.json").read_bytes())
            root = json.loads((path / "manifest.json").read_bytes())
            body = bytearray(payload(path, "fit", 64))
            rows = [
                r
                for (r,) in struct.iter_unpack(
                    "56s", (base[0] / "rows").read_bytes()
                )
            ]
            for i, status, flags in [(0, 1, 0), (9, 2, 5)]:
                struct.pack_into(
                    "<BBHh", body, i * 16 + 6, status, flags, 100, 100
                )
            struct.pack_into(
                "<fHBBHh", body, 18 * 16, math.nan, 65535, 0, 132, 65535, 101
            )
            pin = seal(path, True, plan, root, body)
            for index in (None, tree):
                compare(
                    command(TOOLS[0], base, index, (path, pin, "synthetic")),
                    rows,
                    [ALL],
                    body,
                )

    def test_queries(self):
        for n in (0, 1, 83):
            with self.subTest(n=n), tempfile.TemporaryDirectory() as tmp:
                base, tree, fits, masks = build(Path(tmp), n, TOOLS)
                rows = [
                    r
                    for (r,) in struct.iter_unpack(
                        "56s", (base[0] / "rows").read_bytes()
                    )
                ]
                data = payload(fits[0], "fit", 64)
                queries = [
                    ALL,
                    (*CENTER, 0.0),
                    (*CENTER, 1.2),
                    (82.0, -68.0, 0.001),
                    (0.0, 0.0, 90.0),
                    ALL,
                ]
                for index in (None, tree):
                    control = None
                    for product, policy in [
                        (None, None),
                        (fits, None),
                        (None, "HighContrast"),
                        (fits, "Original"),
                        (fits, "Conservative"),
                        (fits, "HighContrast"),
                    ]:
                        mask = masks[policy] if policy else None
                        flags = payload(mask[0], "mask", 0) if mask else None
                        if mask:
                            self.assertEqual(
                                flags,
                                bytes(
                                    (
                                        [7, 11, 3, 15, 0][i % 5]
                                        & (
                                            0
                                            if policy == "Original"
                                            else (
                                                7
                                                if policy == "Conservative"
                                                else 15
                                            )
                                        )
                                    )
                                    for i in range(n)
                                ),
                            )
                        order = compare(
                            command(TOOLS[0], base, index, product, mask),
                            rows,
                            queries,
                            data if product else None,
                            flags,
                            policy or "Original",
                        )
                        self.assertEqual(order[0], order[-1])
                        if control is not None:
                            self.assertEqual(control, order)
                        control = order
                    if index and n > 32:
                        self.assertNotEqual(control[0], list(range(n)))

    def test_sky(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, tree, fits, masks = build(Path(tmp), 5, TOOLS, True)
            rows = [
                r
                for (r,) in struct.iter_unpack(
                    "56s", (base[0] / "rows").read_bytes()
                )
            ]
            for index in (None, tree):
                compare(
                    command(TOOLS[0], base, index, fits, masks["Original"]),
                    rows,
                    [
                        ALL,
                        (0.0, 0.0, 0.02),
                        (12.0, 90.0, 0.0),
                        (7.0, -90.0, 0.0),
                        (0.0, 0.0, 90.0),
                    ],
                    payload(fits[0], "fit", 64),
                    bytes(5),
                    wide=True,
                )

    def test_capacity(self):
        for n, widths in [(19, (7, 9)), (2051, (1024, 2048))]:
            with tempfile.TemporaryDirectory() as tmp:
                base, tree, fits, masks = build(
                    Path(tmp), n, TOOLS, widths=widths
                )
                mask = masks["HighContrast"]
                cmd = command(TOOLS[0], base, tree, fits, mask)
                rows = [
                    r
                    for (r,) in struct.iter_unpack(
                        "56s", (base[0] / "rows").read_bytes()
                    )
                ]
                modes = ["map", "read", "unknown"]
                if n == 19:
                    modes.extend(["exact", "slots", "bytes"])
                    cat.invoke(*cmd, "fail", error="Injected mapping failure")
                    cat.invoke(*cmd, "overflow", error="Product size overflow")
                orders = [
                    compare(
                        [*cmd, mode],
                        rows,
                        [ALL, (*CENTER, 0.0), ALL],
                        payload(fits[0], "fit", 64),
                        payload(mask[0], "mask", 0),
                        "HighContrast",
                    )
                    for mode in modes
                ]
                self.assertTrue(all(o == orders[0] for o in orders))

    def test_bad_products(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base, tree, fits, masks = build(root, 19, TOOLS)
            mask = masks["HighContrast"]

            def reject(f=fits, m=mask):
                for mode in ("read", "map"):
                    result = subprocess.run(
                        [*command(TOOLS[0], base, tree, f, m), mode],
                        capture_output=True,
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertFalse(result.stdout)

            reject((fits[0], "0" * 64, "synthetic"))
            reject((fits[0], fits[1], "D1"))
            reject(m=(*mask[:2], "Conservative"))
            reject(m=(root / "absent", *mask[1:]))
            other = root / "other"
            other.mkdir()
            _, _, foreign, foreign_masks = build(
                other, 19, TOOLS, revision="different"
            )
            reject(foreign)
            reject(m=foreign_masks["HighContrast"])
            for product, is_fit in [
                (fits, True),
                (mask, False),
                (masks["Original"], False),
                (masks["Conservative"], False),
            ]:
                path, _, name = product
                suffix = "fit" if is_fit else "mask"
                first = path / f"0.{suffix}"
                saved = first.read_bytes()
                for raw in (
                    saved[:-1],
                    saved + b"!",
                    bytes([255]) * len(saved),
                ):
                    first.write_bytes(raw)
                    reject(m=mask if is_fit else product)
                first.write_bytes(saved)
                extra = path / f"00.{suffix}"
                held = root / ("alias" + name)
                first.rename(held)
                first.symlink_to(held)
                reject(m=mask if is_fit else product)
                first.rename(root / ("link" + name))
                held.rename(extra)
                reject(m=mask if is_fit else product)
                first.write_bytes(saved)
                reject(m=mask if is_fit else product)
                extra.rename(root / ("held" + name))
                p = json.loads((path / "plan.json").read_bytes())
                r = json.loads((path / "manifest.json").read_bytes())
                body = payload(path, suffix, 64 if is_fit else 0)

                def reseal(plan=p, meta=r, raw=body):
                    changed = (
                        path,
                        seal(path, is_fit, plan, meta.copy(), raw),
                        name,
                    )
                    if is_fit:
                        reject(changed)
                    else:
                        reject(m=changed)

                reseal(meta=dict(r, ids="0" * 64))
                reseal(dict(p, count=20))
                reseal(dict(p, calibration="a" * 64))
                reseal(dict(p, format="other"))
                if is_fit:
                    for key in ("recipe", "release", "response", "shape"):
                        reseal(dict(p, **{key: "unknown"}))
                    for offset, value in [
                        (4, 99),
                        (6, 4),
                        (7, 128),
                        (8, 255),
                        (12, body[12] ^ 1),
                    ]:
                        bad = bytearray(body)
                        bad[offset] = value
                        reseal(raw=bad)
                    reseal(raw=body[16:32] + body[:16] + body[32:])
                else:
                    for value in (
                        (
                            1
                            if name == "Original"
                            else 10 if name == "Conservative" else 8
                        ),
                        4,
                        16,
                    ):
                        reseal(raw=bytes([value]) + body[1:])
                    reseal(meta=dict(r, kept=123))
                self.assertEqual(seal(path, is_fit, p, r, body), product[1])


if __name__ == "__main__":
    TOOLS = sys.argv[1:]
    unittest.main(argv=sys.argv[:1])
