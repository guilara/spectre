# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Exercise the public spatial executable on a small native fixture."""

import subprocess
import sys
import tempfile
from pathlib import Path

from Test_Catalog import fixture, invoke, require, sha, write_plan


def run(root, spatial, builder):
    def reject(*args):
        result = subprocess.run([spatial, *args], capture_output=True)
        require(result.returncode in (1, 2))

    require("StarSpatial build" in invoke(spatial, "--help")[0])
    reject("--unsupported")
    reject("--help", "extra")
    receipts = root / "receipts"
    receipts.mkdir()
    stripes, _ = fixture(receipts, 65, 1)
    plan = write_plan(root / "plan", stripes)
    base = root / "base"
    pin = invoke(builder, "build", base, plan, 1, 256, 3)[0].split()[0]
    index = root / "spatial"
    key = invoke(spatial, "build", base, pin, index)[0]
    tree = index / "tree"
    good = tree.read_bytes()
    require(key == sha(good))
    require(invoke(spatial, "build", base, pin, root / "repeat") == [key])
    reject("build", base, pin, index)
    verify = ["verify", base, pin, index, key]
    reject("verify", base, "0" * 64, index, key)
    reject("verify", base, pin, index, "0" * 64)
    fields = root / "fields"
    for bad in [
        "q 0 0 1",
        "q 0 0 1 0",
        "q 0 0 1 1001",
        "q 0 0 1 2 extra",
        "q 0 0 1 1.5",
        "q 0 91 1 1",
        "q 0 0 1\n2 0 0 1 1",
    ]:
        fields.write_text(bad)
        reject(*verify, fields)
    fields.write_text("all 0 0 180 1\nwrap 0 0 1 1\n")
    _, candidates, inside, _, wrap = invoke(spatial, *verify, fields)
    for output in (candidates, inside):
        require(sorted(map(int, output.split()[2:])) == list(range(65)))
    require(wrap.startswith("K wrap "))
    require({1, 2, 6, 7} <= set(map(int, wrap.split()[2:])))
    # The first fixture direction (90,30) is on this non-axial
    # hemisphere rim. It must not cancel traversal or enter K.
    fields.write_text("hemi 0 0 90 1\n")
    _, _, exact, unresolved = invoke(spatial, *verify, fields)
    require(unresolved == "U hemi 0")
    require(set(map(int, exact.split()[2:])) == set(range(65)) - {0, 5})
    for damaged in (good[:-1], b"X" + good[1:]):
        tree.write_bytes(damaged)
        reject(*verify)
        reject("verify", base, pin, index, sha(damaged))
    tree.rename(index / "pending")
    reject(*verify)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        run(Path(folder), *sys.argv[1:])
