# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline receipt generation and native verification in separate processes."""

import hashlib
import json
import math
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch


def generate(root):
    import Fixture as f
    from Test_Esa import DOC, Service

    from spectre.IO.StarCatalog import Acquisition as a
    from spectre.IO.StarCatalog import Esa
    from spectre.IO.StarCatalog.Prepare import parse

    folder = root / "esa"
    folder.mkdir()
    yaml = folder / "plan.yaml"
    yaml.write_text(DOC)
    assert Esa.acquire(parse(yaml), Service())["count"] == 3
    for mode in ("base", "deep", "special"):
        folder = root / mode
        folder.mkdir()
        yaml = folder / "plan.yaml"
        doc = f.DOCUMENT
        if mode == "deep":
            doc = doc.replace("19, Breaks: [18]", "21, Breaks: [18,19,20]")
        yaml.write_text(doc)
        plan = parse(yaml)
        archive = f.Archive()
        archive.threshold = 1
        if mode == "special":
            original = f.expected
            wire = f.wire

            def expected(row):
                if row[0] != f.FIRST:
                    return original(row)
                return struct.pack(
                    "<qddfdddBBH",
                    *row[:4],
                    -0.0,
                    math.nan,
                    float.fromhex("-0x1.123456789abcdp+3"),
                    7,
                    0,
                    288,
                )

            def encoded(row):
                if row[0] != f.FIRST:
                    return wire(row)
                origin = b"all_source_astrometry"
                return (
                    struct.pack(
                        ">HqddfdddI",
                        0x480,
                        *row[:4],
                        -0.0,
                        123.0,
                        float.fromhex("-0x1.123456789abcdp+3"),
                        len(origin),
                    )
                    + origin
                    + bytes(4)
                )

            with (
                patch.object(f, "expected", expected),
                patch.object(f, "wire", encoded),
            ):
                a.acquire(plan, archive)
        else:
            a.acquire(plan, archive)
        a.verify(plan)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compact(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def run(root, exe):
    subprocess.run([sys.executable, __file__, "generate", root], check=True)
    folder = root / "esa"
    manifest = json.loads(next((folder / "output").glob("*.esa")).read_bytes())
    assert len(manifest["units"]) == 2
    for index, unit in enumerate(manifest["units"]):
        path = folder / "output" / unit["receipt"]
        args = [
            exe,
            path,
            folder / "cache",
            unit["sha256"],
            "left" if index == 0 else "right",
        ]
        subprocess.run(args, check=True)
        original = path.read_bytes()
        for bad in [
            original.replace(b"esa-local-", b"bad-local-"),
            original.replace(b'"stripe":[', b'"stripe":[300.0,'),
        ]:
            path.write_bytes(bad)
            assert (
                subprocess.run([*args[:3], digest(bad), args[-1]]).returncode
                == 1
            )
        path.write_bytes(original)
    for mode in ("deep", "special", "base"):
        folder = root / mode
        receipt = next((folder / "output").glob("*.json"))
        cache = folder / "cache"
        subprocess.run(
            [exe, receipt, cache, digest(receipt.read_bytes()), mode],
            check=True,
        )

    pristine = receipt.read_bytes()
    info = json.loads(pristine)
    leaf = info["shells"][0]["leaves"][0]
    rows = cache / (leaf["key"] + ".rows")
    raw = rows.read_bytes()
    errors = []

    def reject(pin=None):
        result = subprocess.run(
            [exe, receipt, cache, pin or digest(receipt.read_bytes()), "base"],
            capture_output=True,
            text=True,
        )
        if result.returncode != 1 or "Golden mismatch" in result.stderr:
            raise RuntimeError(
                (result.returncode, result.stdout, result.stderr)
            )
        errors.append(result.stderr.strip())

    reject("0" * 64)
    for old, new in [
        (b'"version":1', b'"version":2'),
        (b"base-observations", b"other"),
        (b"GaiaDR4", b"GaiaDR3"),
        (b"J2017.5", b"J2016.0"),
        (b'"count":3', b'"count":32769'),
        (b'"count":3', b'"count":2'),
        (b"18.0,19.0", b"18.1,19.0"),
        (leaf["key"].encode(), b"../escape"),
        (b'{"count"', b'{"count":3,"count"'),
    ]:
        receipt.write_bytes(pristine.replace(old, new))
        reject()
    for data in (pristine + b" ", pristine[:-2], bytes(4194305)):
        receipt.write_bytes(data)
        reject()
    receipt.write_bytes(pristine)
    for bad in (raw[:-1], raw + raw, raw[::-1]):
        rows.write_bytes(bad)
        reject()
    rows.unlink()
    reject()
    rows.symlink_to(receipt)
    reject()
    rows.unlink()
    rows.write_bytes(raw)
    for ext in (".split", ".control", ".json"):
        path = next(
            p for p in cache.glob("*" + ext) if p.name != "journal.json"
        )
        saved = path.read_bytes()
        path.write_bytes(saved[:-1])
        reject()
        path.write_bytes(saved)

    # Re-seal substituted bytes up to the receipt, leaving the independent
    # control intact. This reaches semantic validation beyond the file hash.
    seal = rows.with_suffix(".json")
    meta = json.loads(seal.read_bytes())
    for offset, bad in [
        (0, raw[:8][::-1]),
        (8, struct.pack("<d", 360.0)),
        (16, struct.pack("<d", 91.0)),
        (24, struct.pack("<f", 18.0)),
        (28, struct.pack("<d", math.inf)),
        (52, b"\x00"),
        (53, b"\x04"),
        (54, b"\x01"),
        (54, b"\x10"),
    ]:
        changed = raw[:offset] + bad + raw[offset + len(bad) :]
        rows.write_bytes(changed)
        meta["sha256"] = digest(changed)
        seal.write_bytes(compact(meta))
        leaf["receipt"] = digest(compact(meta))
        receipt.write_bytes(compact(info))
        reject()
    rows.write_bytes(raw)
    meta["sha256"] = digest(raw)
    seal.write_bytes(compact(meta))
    # Fabricate a fully consistent second shell which reuses a bright ID.
    # Its local hashes all pass. Only a global identity check can reject it.
    info = json.loads(pristine)
    second = info["shells"][1]
    control_path = next(
        p
        for p in cache.glob("*.control")
        if digest(p.read_bytes()) == second["control"]
    )
    control = json.loads(control_path.read_bytes())
    link = second["leaves"][0]
    data = (cache / (link["key"] + ".rows")).read_bytes()
    changed = raw[:8] + data[8:]
    sid = str(struct.unpack("<q", raw[:8])[0])
    control.update(
        ids=[sid], rows={sid: digest(changed)}, sha256=digest(changed)
    )
    control_path.write_bytes(compact(control))
    second["control"] = digest(compact(control))
    meta = json.loads((cache / (link["key"] + ".json")).read_bytes())
    meta.update(control=second["control"], sha256=digest(changed))
    descriptor = {k: v for k, v in meta.items() if k not in ("rows", "sha256")}
    key = digest(compact(descriptor))
    (cache / (key + ".rows")).write_bytes(changed)
    (cache / (key + ".json")).write_bytes(compact(meta))
    link.update(key=key, receipt=digest(compact(meta)))
    receipt.write_bytes(compact(info))
    reject()
    if errors[-1] != "Repeated ID across shells":
        raise RuntimeError(errors[-1])
    print("Rejected", len(errors), "damaged inputs", sorted(set(errors)))


if __name__ == "__main__":
    if sys.argv[1] == "generate":
        generate(Path(sys.argv[2]))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), sys.argv[1])
