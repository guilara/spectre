# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Fresh-process image interoperability and publication failures."""

import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
from ScreenTestLog import artifact, capture, workspace

BASE = 2**53 + 17


def check(ok):
    if not ok:
        raise ValueError("screen mismatch")


def fnv(arrays):
    value = 14695981039346656037
    for a in arrays:
        for byte in a.tobytes():
            value = ((value ^ byte) * 1099511628211) % 2**64
    return value


def verify(
    root,
    side,
    channels,
    attempt,
    nodes=3,
    camera=None,
    generation=BASE + 1,
    sequence=b"pair",
):
    with h5py.File(root / "frame.h5") as f:
        for key, value in {
            "ImageMajor": 1,
            "ImageMinor": 0,
            "Width": 65,
            "Height": 33,
            "Frame": BASE,
            "Nodes": nodes,
            "TileSide": side,
            "Attempt": attempt,
            "Generation": generation,
            "VisibleKeys": 8,
            "ExteriorKeys": 3,
            "Channels": channels,
            "HasProperTime": int(channels == 1),
        }.items():
            check(f[key].dtype == "<u8" and f[key][:].tolist() == [value])
        for key, value in {
            "Run": b"test",
            "Camera": camera or (b"left" if channels == 1 else b"right"),
            "Exposure": b"instant",
            "Pass": b"corrected",
            "Sequence": sequence,
            "Configuration": b"synthetic-v1",
            "Selection": b"sample-v1",
            "Model": b"table-v1",
            "Projection": b"perspective-v1",
            "LengthUnit": b"M",
            "Observer": b"static-v1",
            "OmegaUnit": b"sr",
        }.items():
            check(f[key][0] == value)
        for i in range(channels):
            check(f[f"Name{i}"][0] == f"m{i}".encode())
            check(
                f[f"Unit{i}"][0] == b"model"
                and f[f"Role{i}"][0] == b"component"
            )
            check(f[f"Space{i}"][0] == b"linear")
        check(f["CoordinateTime"][0] == 5.0)
        if channels == 1:
            check(f["ProperTime"][0] == 3.0 and f["ClockOrigin"][0] == b"start")
        else:
            check("ProperTime" not in f)
        check(f["Choices"][:].tolist() == [129, 4])
        owners = f["Owners"][:]
        packs = f["Packs"][:].reshape(nodes, 4)
        keys = [
            "ImageMajor",
            "ImageMinor",
            "Width",
            "Height",
            "Frame",
            "Generation",
            "Attempt",
            "TileSide",
            "Nodes",
            "CoordinateTime",
            "HasProperTime",
        ]
        if channels == 1:
            keys.append("ProperTime")
        keys.extend(
            "Run Camera Sequence Exposure Pass Configuration Observer"
            " Projection Model Selection LengthUnit ClockOrigin Legacy"
            " OmegaUnit Channels".split()
        )
        for i in range(channels):
            keys.extend(
                f"{key}{i}" for key in ("Name", "Unit", "Space", "Role")
            )
        keys.extend("VisibleKeys ExteriorKeys Choices Tiles Owners".split())
        identity = fnv(f[key][:] for key in keys)
        check(
            fnv(f[key][:] for key in keys + ["Packs"])
            == f["ManifestChecksum"][0]
        )
    if nodes == 3:
        check(packs[2].tolist() == [2, 0, 0, 0])
    seen = np.zeros((33, 65), int)
    directory = root / f"attempt-{attempt}"
    check(not (directory / "pack-2.h5").exists())
    for node in range(min(nodes, 2)):
        with h5py.File(directory / f"pack-{node}.h5") as f:
            check(f["Identity"][0] == identity and f["Node"][0] == node)
            rows = f["Rectangles"][:].reshape(-1, 8)
            offset = 0
            for row in rows:
                tile, x, y, w, h, start, count, crc = map(int, row)
                check(owners[tile] == node == int(nodes > 1 and tile % 5 == 0))
                check(
                    tile == (y // side) * ((65 + side - 1) // side) + x // side
                )
                check(
                    x % side == y % side == 0
                    and w == min(side, 65 - x)
                    and h == min(side, 33 - y)
                )
                check(start == offset and count == w * h)
                offset += count
                seen[y : y + h, x : x + w] += 1
                j = (
                    np.arange(y, y + h)[:, None] * 65 + np.arange(x, x + w)
                ).ravel()
                k = j % 7
                means = (j[:, None] + 3 * np.arange(channels)) / 4096.0
                means[np.isin(k, [1, 4, 5])] = 0.0
                means[k == 0] = -0.0
                data = [
                    np.full(count, 2.0**-20),
                    np.take([0.0, 1.0, 0.25, 5e-324, 1.0, 0.0, 0.0], k),
                    np.take([1, 16, 17, 9, 64, 2, 1], k).astype("<u2"),
                    means.ravel(),
                ]
                for key, a in zip(
                    ["Omega", "Unknown", "Causes", "Means"], data
                ):
                    stride = channels if key == "Means" else 1
                    check(f[key].dtype == a.dtype)
                    check(
                        f[key][start * stride : offset * stride].tobytes()
                        == a.tobytes()
                    )
                check(fnv(data) == crc)
            check(
                packs[node].tolist()
                == [
                    node,
                    len(rows),
                    offset,
                    fnv(f[k][:] for k in ["Identity", "Node", "Rectangles"]),
                ]
            )
            for key in ["Omega", "Unknown", "Causes", "Means"]:
                check(
                    f[key].shape
                    == (offset * (channels if key == "Means" else 1),)
                )
    check(np.all(seen == 1))


def run(exe, mode, path, status=0):
    result = capture([exe, mode, path])
    if result.returncode != status:
        raise ValueError(
            f"{mode} {path} returned {result.returncode}, expected {status}"
        )


def test(exe, root):
    paths = root / "paths"
    run(exe, "paths", paths)
    old = (
        paths
        / "run-74657374/camera-66726f6e74/sequence-70616972"
        / f"frame-{BASE}/exposure-696e7374616e74/pass-636f72726563746564"
    )
    for directory in (paths / "saved", old):
        run(exe, "verify", directory / "frame.h5")
        verify(directory, 7, 1, 7, camera=b"front")
    check(
        capture(
            [exe, "compare", old / "frame.h5", paths / "saved/frame.h5"]
        ).returncode
        == 0
    )
    (old / "attempt-7/pack-0.h5").unlink()
    run(exe, "verify", old / "frame.h5", 2)
    run(exe, "write", root)
    for name, side, n, attempt in [
        ("left", 32, 1, BASE),
        ("right", 7, 3, BASE + 1),
    ]:
        run(exe, "read", root / name)
        verify(root / name, side, n, attempt)
    with h5py.File(root / "legacy" / "frame.h5") as file:
        check(
            "Choices" not in file and file["Legacy"][0] == b"grouped-v2:example"
        )
    race = root / "race"
    run(exe, "read", root / "not-published", 2)
    race.mkdir()
    children = []
    for i in (1, 2):
        command = [exe, "race", race, str(i)]
        with artifact(command) as stream:
            children.append(
                subprocess.Popen(
                    command, stdout=stream, stderr=subprocess.STDOUT
                )
            )
    check(sorted(p.wait() for p in children) == [0, 2])
    run(exe, "read", race)
    with h5py.File(race / "frame.h5") as f:
        winner = int(f["Attempt"][0])
    check(winner in (1, 2))
    verify(race, 7, 1, winner)
    for case in [
        "gap",
        "duplicate",
        "offset",
        "type",
        "unit",
        "missing",
        "choices",
        "corrupt",
        "reseal",
        "extra",
        "invalid",
        "stale",
        "lost",
        "visible",
        "exterior",
        "padding",
    ]:
        out = root / case
        out.mkdir()
        source = root / "left"
        shutil.copyfile(source / "frame.h5", out / "frame.h5")
        path = out / f"attempt-{BASE}"
        shutil.copytree(source / path.name, path)
        pack = path / "pack-0.h5"
        if case == "invalid":
            pack.write_bytes(b"bad")
        elif case == "missing":
            pack.rename(path / "other")
        elif case in (
            "unit",
            "choices",
            "stale",
            "lost",
            "visible",
            "exterior",
            "padding",
        ):
            with h5py.File(out / "frame.h5", "r+") as f:
                if case == "unit":
                    f["Unit0"][0] = b"sr"
                elif case == "stale":
                    f["Attempt"][0] = 1
                elif case == "visible":
                    f["VisibleKeys"][0] = 2**27 + 1
                elif case == "exterior":
                    f["ExteriorKeys"][0] = 2**26 + 1
                elif case == "padding":
                    f["Choices"][1] = 128
                elif case == "lost":
                    del f["Choices"]
                else:
                    f["Choices"][1] = 0
        else:
            with h5py.File(pack, "r+") as f:
                if case == "type":
                    data = f["Causes"][:]
                    del f["Causes"]
                    f["Causes"] = data.astype("<u4")
                elif case == "extra":
                    f["UnsupportedMap"] = [1]
                elif case == "reseal":
                    f["Means"][1] = 9.0
                    f["Rectangles"][7] = fnv(
                        f[key][:1024]
                        for key in ("Omega", "Unknown", "Causes", "Means")
                    )
                elif case == "corrupt":
                    f["Means"][0] = 9.0
                else:
                    f["Rectangles"][
                        {"gap": 1, "duplicate": 8, "offset": 5}[case]
                    ] = {"gap": 31, "duplicate": 1, "offset": 2**63}[case]
            if case == "corrupt":
                run(exe, "quick", out)
        run(exe, "read", out, 2)


if __name__ == "__main__":
    with workspace() as tmp:
        test(sys.argv[1], Path(tmp))
        print("Verified image publication, races and corruption rejection")
