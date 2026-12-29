# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Run ScreenTiles with dispatch denied and check the published observation."""

import copy
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
import yaml
from Test_ScreenImage import check, fnv


def launch(command, root, valid=True):
    result = subprocess.run(
        command,
        cwd=root,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=50,
    )
    if (result.returncode == 0) != valid:
        raise ValueError(result.stdout[-4000:])
    return result.stdout


def decode(path, camera="front", sequence="preview", frame=9007199254741009):
    with h5py.File(path / "frame.h5") as f:
        meta = {key: field[:] for key, field in f.items()}
    width, height, side, attempt = [
        int(meta[key][0]) for key in ("Width", "Height", "TileSide", "Attempt")
    ]
    check(meta["Frame"].dtype == "<u8" and int(meta["Frame"][0]) == frame)
    check(
        meta["Camera"][0] == camera.encode()
        and meta["Sequence"][0] == sequence.encode()
        and meta["Run"][0] == b"demo"
    )
    check(meta["Exposure"][0] == b"instant" and meta["Pass"][0] == b"corrected")
    check(
        meta["VisibleKeys"][0] == width * height * 8
        and meta["Choices"].dtype == "u1"
    )
    check(
        [meta[f"Name{i}"][0].decode() for i in range(8)]
        == "white dirR dirG dirB checker bandR bandG bandB".split()
    )
    check(not meta["Owners"].any())
    seen = np.zeros((height, width), int)
    image = np.empty((height, width, 14))
    with h5py.File(path / f"attempt-{attempt}" / "pack-0.h5") as f:
        rows = f["Rectangles"][:].reshape(-1, 8)
        receipt = fnv(f[key][:] for key in ("Identity", "Node", "Rectangles"))
        check(meta["Packs"].tolist() == [0, len(rows), width * height, receipt])
        check(len(rows) == len(meta["Owners"]))
        offset = 0
        for i, row in enumerate(rows):
            tile, x, y, w, h, start, n, checksum = map(int, row)
            check(
                i
                == tile
                == y // side * ((width + side - 1) // side) + x // side
            )
            check(
                x % side == y % side == 0
                and w == min(side, width - x)
                and h == min(side, height - y)
            )
            check(n == w * h and start == offset)
            offset += n
            arrays = []
            for key, k in zip(
                ("Omega", "Unknown", "Causes", "Means", "Assessment"),
                (1, 1, 1, 8, 4),
            ):
                check(f[key].dtype == ("<u2" if key == "Causes" else "<f8"))
                arrays.append(f[key][k * start : k * offset].reshape(n, k))
            check(fnv(arrays) == checksum)
            omega, unknown, causes, means, fractions = arrays
            check(np.array_equal(causes, np.where(unknown == 0, 512, 768)))
            check(
                np.all(omega > 0)
                and np.allclose(fractions.sum(axis=1), 1, atol=1e-12, rtol=0)
            )
            image[y : y + h, x : x + w] = np.column_stack(
                [omega, unknown, means, fractions]
            ).reshape(h, w, 14)
            seen[y : y + h, x : x + w] += 1
    check((seen == 1).all())
    return meta, image


def trajectory(deck, root, run):
    source = Path(deck).with_name("ScreenTrajectory.yaml").read_text()
    check("Action: Synthetic" in source and "Render" not in source)
    run(root, 1, source, True)
    for key, value in [
        ("Epoch: 2", "Epoch: 1"),
        ("Epoch: 2", "Epoch: .inf"),
        ("Frame: 9007199254741011", "Frame: 9007199254741010"),
        ("Epoch: 2", "ProperTime: 1"),
        ("Epoch: 2", "Epoch: 2\n          ProperTime: 1"),
        ("Generation: 9711", "Generation: 18446744073709551614"),
        ("Epoch: 2", "Epoch: 2\n          Motion: Static"),
        ("Events:", "ClockOrigin: start\n      Events:"),
        ("0.8944271909999159", "0.2"),
    ]:
        log = run(root, 1, source.replace(key, value), True, False)
        check("REQUEST_SOLVE" not in log and "START," not in log)

    document = list(yaml.safe_load_all(source))[1]
    options = document["ScreenTiles"]["PhysicalFrame"]
    events = options["Trajectory"]["Events"]
    first = events[0]["Frame"]

    def deck_for(indices, single=False, slots=1):
        cfg = copy.deepcopy(document)
        settings = cfg["ScreenTiles"]["PhysicalFrame"]
        current = settings["Trajectory"]
        settings["Execution"]["WriterSlots"] = slots
        current["Events"] = [
            dict(events[i % 3], Epoch=i, Frame=first + i) for i in indices
        ]
        if single:
            e = settings.pop("Trajectory")["Events"][0]
            settings["Execution"]["Image"]["Frame"] = e.pop("Frame")
            settings["Observer"] = e
        return "Executable: ScreenTiles\n---\n" + yaml.safe_dump(cfg)

    def frames(d):
        return sorted(p.parent for p in d.rglob("frame.h5"))

    controls = []
    for i in range(16):
        folder = root / f"single{i}"
        run(folder, 1, deck_for([i], True))
        (path,) = frames(folder)
        controls.append(decode(path, frame=first + i))
    for count, pes, slots in [(1, 1, 1), (3, 2, 1), (16, 4, 2)]:
        folder = root / f"sequence{count}"
        log = run(folder, pes, deck_for(range(count), slots=slots))
        check(log.count("FRAME_DRAIN,") == count)
        check(log.count("IMAGE_DRAINED") == 1)
        paths = frames(folder)
        check(len(paths) == count)
        for i, path in enumerate(paths):
            meta, pixels = decode(path, frame=first + i)
            ref, control = controls[i]
            check(meta.keys() == ref.keys())
            check(int(meta["Generation"][0]) == 9711 + i)
            for k in meta.keys() - {"Generation", "Packs", "ManifestChecksum"}:
                check(meta[k].tobytes() == ref[k].tobytes())
            check(pixels.tobytes() == control.tobytes())
            check(f"FRAME_DRAIN,{first+i},{9711+i},6" in log)
    # Only one active tile for four PEs, with a clock and no direct keys.
    small = copy.deepcopy(document)
    frame = small["ScreenTiles"]["PhysicalFrame"]
    frame.update(Width=6, Height=5, DirectBudget="EligibleV1 Absolute 0")
    timeline = frame["Trajectory"]
    timeline["ClockOrigin"] = "test"
    for i, event in enumerate(timeline["Events"]):
        event["ProperTime"] = 0.25 * i
    folder = root / "idle"
    text = "Executable: ScreenTiles\n---\n" + yaml.safe_dump(small)
    run(folder, 4, text)
    check(len(frames(folder)) == 3)
    for i, path in enumerate(frames(folder)):
        meta, _ = decode(path, frame=first + i)
        check(len(meta["Owners"]) == 1 and not meta["Choices"].any())
        check(
            meta["ProperTime"][0] == 0.25 * i
            and meta["ClockOrigin"][0] == b"test"
        )
    for change in ({"Top": [0, 0, 0, 0]}, {"ProperTime": 0.25}):
        broken = copy.deepcopy(small)
        broken["ScreenTiles"]["PhysicalFrame"]["Trajectory"]["Events"][
            -1
        ].update(change)
        log = run(
            root,
            1,
            "Executable: ScreenTiles\n---\n" + yaml.safe_dump(broken),
            True,
            False,
        )
        check("REQUEST_SOLVE" not in log and "START," not in log)
    mid = frames(root / "single1")[0].relative_to(root / "single1")
    for collision in (True, False):
        folder = root / f"fault{collision}"
        if collision:
            run(folder, 1, deck_for([1], True))
            saved = (folder / mid / "frame.h5").read_bytes()
        else:
            (folder / mid).mkdir(parents=True)
            (folder / mid / "attempt-1").write_text("blocked")
        log = run(folder, 2, deck_for(range(3)), valid=False)
        check(f"FRAME_FAILED,{first+1}" in log)
        check(
            log.count("IMAGE_PUBLISHED,") == 1
            and "IMAGE_OPEN,9713" not in log
            and log.count("START,") == 2
        )
        check(len(frames(folder)) == 1 + int(collision))
        decode(frames(folder)[0], frame=first)
        if collision:
            check(saved == (folder / mid / "frame.h5").read_bytes())


def exercise(launcher, exe, reader, deck, root):
    text = Path(deck).read_text()
    check("Action: Synthetic" in text and "Render" not in text)

    def run(folder, pes, options, parse=False, valid=True):
        folder.mkdir(exist_ok=True)
        (folder / "input.yaml").write_text(options)
        command = [
            launcher,
            "++local",
            f"+p{pes}",
            exe,
            "--input-file",
            "input.yaml",
        ]
        if parse:
            command.append("--check-options")
        return launch(command, folder, valid)

    run(root, 1, text, True)
    trajectory(deck, root, run)
    for old, new in [
        ("WriterSlots: 1", "WriterSlots: 0"),
        ("Side: 7", "Side: 33"),
        ("Run: demo", "Run: ../invalid"),
        ("Attempt: 1", "RecoverFrom: 1"),
        ("Frame: 9007199254741009", "ProperTime: 1."),
    ]:
        run(root, 1, text.replace(old, new), True, False)
    check(
        "IMAGE_PLAN"
        in run(root, 1, text.replace("Action: Synthetic", "Action: Validate"))
    )
    check(not (root / "images").exists())
    grouped = root / "grouped"
    run(grouped, 1, Path(deck).with_name("ScreenGrouped.yaml").read_text())
    data = grouped / "grouped_202" / "a1"
    control = np.concatenate(
        [
            np.fromfile(data / f"{i}.sti2", "<f8", offset=96).reshape(
                11, -1, 14
            )
            for i in range(2)
        ],
        axis=1,
    )
    proof = (data / "decision").read_bytes()[504:-8]
    logical = (
        Path("images")
        / ("run-" + b"demo".hex())
        / ("camera-" + b"front".hex())
        / ("sequence-" + b"preview".hex())
        / "frame-9007199254741009"
        / ("exposure-" + b"instant".hex())
        / ("pass-" + b"corrected".hex())
    )
    for pes, origin, offset in [
        (1, 0, 9007199254741009),
        (2, 9007199254741000, 9),
        (4, 9007199254741000, 9),
    ]:
        d = root / f"pe{pes}"
        log = run(
            d,
            pes,
            text.replace(
                "Frame: 9007199254741009", f"Frame: {origin + offset}"
            ).replace("WriterSlots: 1", f"WriterSlots: {min(pes,2)}"),
        )
        check(
            log.count("IMAGE_PUBLISHED,") == 1
            and log.count("IMAGE_WAIT,") == 6
            and "IMAGE_DRAINED" in log
        )
        path = d / logical
        meta, pixels = decode(path)
        check(
            meta["Choices"].tobytes() == proof
            and pixels.tobytes() == control.tobytes()
        )
        check(meta["HasProperTime"][0] == 0 and "ProperTime" not in meta)
        check(meta["Generation"][0] == 9711 and meta["CoordinateTime"][0] == 0)
        if pes == 1:
            expected = meta
            launch([reader, "repack", path, d / "sync"], d)
            other, copy = decode(d / "sync")
            check(
                copy.tobytes() == pixels.tobytes()
                and all(np.array_equal(expected[k], other[k]) for k in expected)
            )
            winner = (path / "frame.h5").read_bytes()
            fail = run(
                d, 1, text.replace("Attempt: 1", "Attempt: 2"), valid=False
            )
            check(
                "IMAGE_PUBLISHED" not in fail
                and "HDF5 ScreenWriter failed" in fail
            )
            check(winner == (path / "frame.h5").read_bytes())
        else:
            check(all(np.array_equal(expected[k], meta[k]) for k in expected))
    for camera, sequence in [("rear", "preview"), ("front", "next")]:
        d = root / "pe2"
        run(
            d,
            2,
            text.replace("Camera: front", f"Camera: {camera}").replace(
                "Sequence: preview", f"Sequence: {sequence}"
            ),
        )
        other_path = (
            str(logical)
            .replace(b"front".hex(), camera.encode().hex())
            .replace(b"preview".hex(), sequence.encode().hex())
        )
        other, copy = decode(d / other_path, camera, sequence)
        check(other["CoordinateTime"][0] == 0)
        check(
            other["Choices"].tobytes() == proof
            and copy.tobytes() == control.tobytes()
        )
    check(len(list(d.rglob("frame.h5"))) == 3)
    large = (
        text.replace("Width: 18", "Width: 57")
        .replace("Height: 11", "Height: 51")
        .replace("Fraction 1 10", "Fraction 1 1")
        .replace(
            "Frame: 9007199254741009",
            "Frame: 9007199254741009\n        ProperTime: 2.5\n       "
            " ClockOrigin: start",
        )
    )
    log = run(root, 4, large)
    meta, pixels = decode(root / logical)
    check(len(meta["Owners"]) == 72 and meta["Choices"][57 * 51 :].any())
    check(meta["ProperTime"][0] == 2.5 and meta["ClockOrigin"][0] == b"start")
    check(log.count("IMAGE_WAIT,") == 72)
    print(
        "Verified 1/2/4 PE publication, collision, proof, synchronous repack"
        " and 72 tiles."
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        exercise(*sys.argv[1:], Path(d))
