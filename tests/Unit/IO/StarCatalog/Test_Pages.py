# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Cross-language offline verification and re-sealed corruption tests."""

import hashlib
import json
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def generate(root):
    # Fixture installs socket and child-process denial in this process.
    from Test_PageStream import A, Esa, Pages, Service, golden, plan, sample

    rows = sample()
    strict = plan(root / "strict", True)
    service = Service(rows)
    legacy = Esa.acquire(strict, service, lambda: 0)
    assert legacy["scope"] == "ESA local delivery only"
    print("strict", len(service.calls))
    for name, n, top, capacity in [
        ("tiny", 12, 3, 4),
        ("empty", 0, 2, 4),
        ("multi", 801, 150, 1000),
        ("retry", 12, 6, 4),
    ]:
        p = plan(root / name)
        data = sample(n)
        service = Service(
            data, [A.Failure(503), b"OVERFLOW"] if name == "retry" else []
        )
        if name == "retry":
            try:
                Pages.prepare(p, service, lambda: 0, top=top, capacity=capacity)
            except A.Deferred:
                pass
            else:
                raise AssertionError("Missing cooldown")
        pin = Pages.prepare(p, service, lambda: 5, top=top, capacity=capacity)
        calls = len(service.calls)
        receipt = Pages.verify(p, pin)
        assert len(service.calls) == calls and receipt["count"] == n
        state = json.loads((p.cache / "journal.json").read_bytes())["state"]
        (root / name / "pin").write_text(pin)
        (root / name / "truth").write_bytes(golden(data))
        print(name, calls, state["wire"], state["decoded"], pin)
        if name == "tiny":
            assert len(receipt["units"]) == 3 and calls == 15
            assert len({r[0] for r in receipt["units"][0][2][0][0][1]}) > 1
            assert (
                sum(
                    any(r[0] == 9 for r in u[2][0][0][1])
                    for u in receipt["units"]
                )
                == 3
            )
        if name == "multi":
            assert len(receipt["units"][0][2][0]) == 2


def digest(b):
    return hashlib.sha256(b).hexdigest()


def compact(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True).encode()


def run(root, exe):
    subprocess.run([sys.executable, __file__, "generate", root], check=True)

    def call(args, expected=None):
        result = subprocess.run([exe, *args], capture_output=True)
        if expected is None:
            assert result.returncode == 1 and not result.stdout, result
        else:
            assert result.returncode == 0, result.stderr
            assert bytes.fromhex(result.stdout.decode()) == expected

    for name in ["tiny", "empty", "multi", "retry"]:
        d = root / name
        call([d / "cache", (d / "pin").read_text()], (d / "truth").read_bytes())
    legacy = root / "strict"
    receipt = next((legacy / "output").glob("*.json"))
    call(
        [receipt, legacy / "cache", digest(receipt.read_bytes())],
        (root / "tiny" / "truth").read_bytes(),
    )
    cache = root / "tiny" / "cache"
    path = cache / "rank.json"
    saved = path.read_bytes()
    call([cache, "0" * 64])
    call([path, cache, digest(saved)])

    def reject(obj):
        data = compact(obj)
        path.write_bytes(data)
        call([cache, digest(data)])
        path.write_bytes(saved)

    for key, value in [
        ("scope", "esa-local-delivery"),
        ("version", 2),
        ("count", 11),
        ("journal", "a"),
    ]:
        obj = json.loads(saved)
        obj[key] = value
        reject(obj)
    for attack in range(10):
        obj = json.loads(saved)
        units = obj["units"]
        refs = units[0][2][0][0][1]
        pages = obj["pages"]
        if attack == 0:
            refs[0][1] = 999
        if attack == 1:
            refs[0] = refs[1]
        if attack == 2:
            refs.reverse()
        if attack == 3:
            refs.pop()
        if attack == 4:
            units[0][1] = 0.1
        if attack == 5:
            units.pop()
        if attack == 6:
            pages.reverse()
        if attack == 7:
            pages.pop()
        if attack == 8:
            pages[3][2] = 1
        if attack == 9:
            units[0] = json.loads(
                (root / "empty" / "cache" / "rank.json").read_bytes()
            )["units"][0]
        reject(obj)
    # Re-seal the journal and root. A valid hash cannot repair a
    # contradictory footprint or a missing attempt.
    journal = cache / "journal.json"
    original = journal.read_bytes()
    for attack in ["cone", "attempt", "charge"]:
        record = json.loads(original)
        state = record["state"]
        ops = state["operations"]
        if attack == "cone":
            ops["shells"][0]["cone"][0] = 1.0
        elif attack == "attempt":
            ops["attempts"].pop()
        else:
            state["wire"] += 1
        record["sha256"] = digest(compact(state))
        journal.write_bytes(compact(record))
        obj = json.loads(saved)
        obj["journal"] = digest(journal.read_bytes())
        reject(obj)
    journal.write_bytes(original)

    # Match the inner extrema while duplicating an ID across shells.
    obj = json.loads(saved)
    previous = {}
    for i in (2, 7, 13):
        p = cache / f"{i}.page"
        previous[p] = p.read_bytes()
        if i == 2:
            values = json.loads(previous[p])
            values["values"][4] = 0
            p.write_bytes(compact(values))
        else:
            p.write_bytes(bytes(8) + previous[p][8:])
        obj["pages"][i][5] = digest(p.read_bytes())
    # Recompute the affected leaf digest as well.
    for _, _, shells in obj["units"]:
        for leaf in shells[1]:
            leaf[0] = digest(
                b"".join(
                    (cache / f"{j}.page").read_bytes()[56 * r : 56 * (r + 1)]
                    for j, r in leaf[1]
                )
            )
    reject(obj)
    for p, data in previous.items():
        p.write_bytes(data)
    for i, offset, replacement in [
        (1, 0, b""),
        (3, 8, struct.pack("<d", 1.0)),
        (9, 28, struct.pack("<d", 42.0)),
        (9, 54, b"\xff\xff"),
        (9, 24, struct.pack("<f", 19.0)),
        (9, 0, struct.pack("<q", 1)),
        (9, 8, struct.pack("<d", 1.0)),
    ]:
        obj = json.loads(saved)
        p = cache / f"{i}.page"
        original = p.read_bytes()
        if i == 1:
            data = json.loads(original)
            data["values"][2] = 2016.0
            changed = compact(data)
        else:
            changed = (
                original[:offset]
                + replacement
                + original[offset + len(replacement) :]
            )
        p.write_bytes(changed)
        obj["pages"][i][5] = digest(changed)
        for _, _, shells in obj["units"]:
            for leaves in shells:
                for leaf in leaves:
                    leaf[0] = digest(
                        b"".join(
                            (cache / f"{j}.page").read_bytes()[
                                56 * r : 56 * (r + 1)
                            ]
                            for j, r in leaf[1]
                        )
                    )
        if offset == 28:
            # Native trusts the producer for wire conversion.
            path.write_bytes(compact(obj))
            truth = (root / "tiny" / "truth").read_bytes()
            call(
                [cache, digest(compact(obj))],
                truth[:28] + replacement + truth[36:],
            )
            path.write_bytes(saved)
        else:
            reject(obj)

        p.write_bytes(original)
    call([cache, digest(saved)], (root / "tiny" / "truth").read_bytes())


if __name__ == "__main__":
    if sys.argv[1] == "generate":
        generate(Path(sys.argv[2]))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), sys.argv[1])
