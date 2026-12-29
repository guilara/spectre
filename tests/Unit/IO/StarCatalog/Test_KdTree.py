# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Re-seal malformed KD trees and compare fresh native processes."""

import struct
import sys
import tempfile
from pathlib import Path

from Test_Catalog import QUERIES, fixture, invoke, require, sha, write_plan


def malformed(exe, root):
    tree = root / "64" / "tree"
    good = tree.read_bytes()
    require(good[:8] == b"DR4KD1LE" and len(good) == 612)
    invoke(exe, "equal", tree.parent, sha(good))
    invoke(exe, "equal", tree.parent, "0" * 64, error="checksum")
    for raw, message in [
        (good[:-1], "mapped"),
        (good + b"x", "mapped"),
        (good[:8], "mapped"),
        (b"DR3" + good[3:], "source"),
        (good[:176] + good[304:432] + good[176:304] + good[432:], "partition"),
    ]:
        tree.write_bytes(raw)
        invoke(exe, "equal", tree.parent, sha(raw), error=message)
    for offset, value, message in [
        (8, 0, "source"),
        (20, 0, "source"),
        (48, 0, "source"),
        (176, 64, "permutation"),
        (180, 0, "permutation"),
        (432, 1, "range"),
        (440, 1, "topology"),
        (444, 0, "bounds"),
        (500, 3, "leaf"),
    ]:
        raw = bytearray(good)
        if offset == 444:
            struct.pack_into("<d", raw, offset, 2.0)
        else:
            struct.pack_into("<I", raw, offset, value)
        tree.write_bytes(raw)
        invoke(exe, "equal", tree.parent, sha(raw), error=message)
    tree.rename(tree.parent / "pending")
    invoke(exe, "equal", tree.parent, sha(good), error="mapped")


def run(root, exe, base_exe):
    invoke(exe, "fixtures", root)
    malformed(exe, root)
    receipts = root / "receipts"
    receipts.mkdir()
    stripes, truth = fixture(receipts, 34000, 10)
    plan = write_plan(root / "plan", stripes)
    base = root / "base"
    pin = invoke(base_exe, "build", base, plan, 10, 256, 3)[0].split()[0]
    index = root / "index"
    key = invoke(exe, "build", index, base, pin)[0]
    require(sha((index / "tree").read_bytes()) == key)
    invoke(exe, "open", index, base, pin, key, queries=QUERIES)
    require((base / "rows").read_bytes() == truth)
    invoke(exe, "build", root / "stale", base, "0" * 64, error="identity")
    empty = root / "empty"
    empty.mkdir()
    write_plan(plan, fixture(empty, 0, 1)[0])
    base = root / "no-rows"
    pin = invoke(base_exe, "build", base, plan, 1, 256, 3)[0].split()[0]
    index = root / "empty-index"
    key = invoke(exe, "build", index, base, pin)[0]
    invoke(exe, "open", index, base, pin, key, queries=QUERIES)
    print("34000 base rows verified, two handles, forward and reverse")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        run(Path(directory), *sys.argv[1:])
