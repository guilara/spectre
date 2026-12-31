# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline survey import. Keep selected rows and their locations inseparable."""

import csv
import hashlib
import io
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from . import Acquisition as A
from . import Gaia
from .Survey import dump, need, sha
from .SurveySource import ROW, checked, read_partition, validate_source_manifest

LOCATION = np.dtype([("part", "<u4"), ("offset", "<u4"), ("mask", "u1")])
STREAM = np.dtype([("measurement", "V56"), ("location", LOCATION)])


def load_mask(selection, pin, store, keys):
    """Authenticate the mask and align to sorted int64 IDs."""
    raw = checked(selection, pin, len(keys) + 512)
    tag, rel, n, kd, ordered, design, evidence, h = raw[:512].decode().split()
    need(
        tag == "G3C1a1"
        and rel == "DR4"
        and int(n) == len(keys) == len(raw) - 512
        and sha(raw[512:]) == h,
        "mask identity",
    )
    with store.open("rb") as f:
        digest = hashlib.sha256()
        for data in iter(lambda: f.read(1 << 20), b""):
            digest.update(data)
        need(digest.hexdigest() == kd, "mask store digest")
        f.seek(520)
        f.seek(int.from_bytes(f.read(8), "little"))
        ids = np.empty(len(keys), "<i8")
        for start in range(0, len(keys), 65536):
            size = min(65536, len(keys) - start)
            ids[start : start + size] = np.fromfile(f, ROW, size)["source_id"]
    need(sha(ids) == ordered, "cold ID order")
    order = ids.argsort()
    flags = np.frombuffer(raw, "u1", offset=512)[order]
    need(
        np.array_equal(ids[order], keys) and flags.max() < 32, "mask alignment"
    )
    for f in np.unique(flags):
        need(
            (not f & 4 or f & 1)
            and (not f & 8 or f & 16)
            and (not f & 24 or f & 2),
            "mask bits",
        )
    return flags


def selection_plan(parts, selection, selection_pin, complete):
    if complete:
        need(not selection and not selection_pin, "conflicting selections")
        return {i: None for i in range(len(parts))}
    need(
        selection and selection_pin,
        "explicit selection and pin or --complete required",
    )
    text = checked(selection, selection_pin, 96 << 20).decode()
    files = {r["file"]: i for i, r in enumerate(parts)}
    items = {}
    size = 0
    for row in csv.DictReader(io.StringIO(text)):
        need(None not in row and row["file"] in files, "invalid selection")

        i = files[row["file"]]
        if "row" in row:
            values = [int(row["row"])]
        else:
            start, stop = int(row["start"]), int(row["stop"])
            need(0 <= start < stop <= parts[i]["count"], "selection extent")
            values = range(start, stop)
        size += len(values)
        need(size <= 250000, "pilot size")
        group = items.setdefault(i, {})
        for k in values:
            need(
                0 <= k < parts[i]["count"] and k not in group,
                "repeated or invalid selection",
            )
            group[k] = row if "row" in row else None
    need(0 < sum(map(len, items.values())) <= 250000, "pilot size")
    return items


def selected(root, parts, items, keys, flags):
    for i, group in items.items():
        rows = read_partition(root, parts[i])
        offsets = (
            np.arange(len(rows)) if group is None else np.array(sorted(group))
        )
        x = rows[offsets]
        if group:
            for j, k in enumerate(offsets):
                record = group[k]
                if record:
                    need(
                        str(x["source_id"][j]) == record["id"]
                        and sha(x[j].tobytes()) == record["sha"],
                        "selection identity",
                    )
        packet = np.empty(len(x), STREAM)
        packet["measurement"] = x.view("V56")
        loc = packet["location"]
        loc["part"] = i
        loc["offset"] = offsets
        loc["mask"] = (
            255
            if flags is None
            else flags[np.searchsorted(keys, x["source_id"])]
        )
        yield packet


def verify_import(folder, pin, native, description, batches, complete_ids):
    """Rejoin the parents by binary search in the native base."""
    subprocess.run([native, folder, pin], check=True)
    need((folder / "import.json").read_bytes() == description, "wrong import")
    rows = np.memmap(folder / "rows", mode="r", dtype=ROW)
    loc = np.memmap(folder / "locations", mode="r", dtype=LOCATION)
    ids = rows["source_id"].copy() if complete_ids is None else complete_ids
    need(len(ids) == len(loc) and (ids[1:] > ids[:-1]).all(), "order")
    count = 0
    for packet in batches():
        ix = np.searchsorted(ids, packet["measurement"].view(ROW)["source_id"])
        need(
            rows[ix].tobytes() == packet["measurement"].tobytes()
            and loc[ix].tobytes() == packet["location"].tobytes(),
            "measurement or provenance",
        )
        count += len(ix)
    need(count == len(ids), "missing rows")
    result = dict(count=count, pin=pin)
    if loc["mask"][0] != 255:
        result.update(
            B=int(np.count_nonzero((loc["mask"] & 4) == 0)),
            C=int(np.count_nonzero((loc["mask"] & 12) == 0)),
        )
    return result


def prepare(
    parent,
    pin,
    evidence,
    output,
    selection,
    selection_pin,
    complete,
    mask,
    mask_pin,
    store,
    chunk,
    fan,
    verify,
    native_dir,
):
    start = time.monotonic()
    output = output.absolute()
    need(
        output.parent.resolve() == output.parent and not output.is_symlink(),
        "unsafe destination",
    )
    if not verify:
        need(not output.exists(), "destination exists")
    root, pop, parts, keys, _ = validate_source_manifest(parent, pin, evidence)
    need(not output.is_relative_to(root), "output inside acquisition")
    flags = None
    stats = {}
    if Path(parent).resolve().name == "catalogue.json":
        need(mask, "historical Original requires the mask bundle")
    if mask or mask_pin or store:
        need(
            pop == "Original" and mask and mask_pin and store,
            "only Original accepts a complete mask bundle",
        )
        flags = load_mask(mask, mask_pin, store, keys)
        stats.update(
            parentB=int(np.count_nonzero((flags & 4) == 0)),
            parentC=int(np.count_nonzero((flags & 12) == 0)),
        )
    stats["source_seconds"] = time.monotonic() - start
    items = selection_plan(parts, selection, selection_pin, complete)
    inventory = [[r["file"], r["count"], r["sha256"]] for r in parts]
    size = len(keys) if complete else sum(map(len, items.values()))
    description = dump(
        dict(
            format="GaiaImport1",
            population=pop,
            parent=pin,
            evidence=evidence,
            schema=Gaia.SCHEMA,
            inventory=inventory,
            scope="complete" if complete else "pilot",
            selection=selection_pin,
            count=size,
            mask=mask_pin,
            layout="<IIB",
        )
    )

    def batches():
        return selected(root, parts, items, keys, flags)

    complete_ids = keys if complete else None
    verifier = native_dir / "StarVerifyCatalog"
    if verify:
        return verify_import(
            output, verify, verifier, description, batches, complete_ids
        )
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "base"
        stage.mkdir()
        A._write(stage / "import.json", description)
        t = time.monotonic()
        with subprocess.Popen(
            [
                native_dir / "StarImportCatalog",
                stage,
                str(size),
                str(chunk),
                str(fan),
                sha(description),
            ],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
        ) as proc:
            for batch in batches():
                proc.stdin.write(batch.tobytes())
            proc.stdin.close()
            reply = proc.stdout.read()
            need(proc.wait() == 0, "native import failed")
        seal, peak, inputs, sorting, merge, check = reply.decode().split()
        stats.update(
            import_seconds=time.monotonic() - t,
            runs=(size + chunk - 1) // chunk,
            peak_run_bytes=int(peak),
            fan=int(inputs),
            sort_seconds=float(sorting),
            merge_and_write_seconds=float(merge),
            native_check_seconds=float(check),
        )
        t = time.monotonic()
        stats.update(
            verify_import(
                stage, seal, verifier, description, batches, complete_ids
            )
        )
        stats["readback_seconds"] = time.monotonic() - t
        for p in stage.iterdir():
            with p.open("rb") as f:
                os.fsync(f.fileno())
        A._sync(stage)
        need(
            not output.exists() and not output.is_symlink(),
            "destination appeared",
        )
        stage.rename(output)
        A._sync(output.parent)
    return stats
