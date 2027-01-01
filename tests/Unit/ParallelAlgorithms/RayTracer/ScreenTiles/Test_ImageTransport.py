# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Run ScreenTiles with dispatch denied and check the published observation."""

import copy
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import yaml
from ScreenTestLog import capture, workspace
from Test_ScreenImage import check, fnv


def launch(command, root, valid=True):
    result = capture(
        command,
        cwd=root,
        timeout=50,
    )
    if (result.returncode == 0) != valid:
        raise ValueError(
            f"{root} returned {result.returncode}, expected success={valid}"
        )
    return result.stdout


def decode(path, camera="front", sequence="preview", frame=9007199254741009):
    manifest = path if path.name == "frame.h5" else path / "frame.h5"
    path = manifest.parent
    with h5py.File(manifest) as f:
        meta = {
            key: np.atleast_1d(value)
            for group in f.values()
            for key, value in group.attrs.items()
        }
        meta.update(
            {
                key: field[:]
                for group in f.values()
                for key, field in group.items()
            }
        )
        meta["Camera"] = meta.pop("Name")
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
        [r["Name"].decode() for r in meta["Descriptors"]]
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


def load(directory, name):
    return list(yaml.safe_load_all((Path(directory) / name).read_text()))[1]


def fixture(directory, sequence=False):
    document = load(directory, "ScreenSelfTest.yaml")
    cfg = document["ScreenTiles"]
    check(cfg["Diagnostic"] == "Synthetic")
    cfg["Parallelization"] = dict(TileSide=7, Generation=9711)
    cfg["Output"].update(Directory="images", Run="demo", Sequence="preview")
    camera = cfg["Camera"]
    first = 9007199254741009
    camera["Observer"].update(Frame=first, LookAt=[0, 1, 0])
    if sequence:
        # Borrow only the explicit legs and positions, never the Render task.
        source = load(directory, "ScreenSequence.yaml")["ScreenTiles"]
        events = source["Camera"]["Trajectory"]["TimedEvents"]
        for i, event in enumerate(events):
            del event["ProperTime"]
            event["Frame"] = first + i
        events[1].update(Top=[0, 0, 0, -1], Right=[0, 0, -1, 0])
        del camera["Observer"]
        camera["Trajectory"] = dict(Events=events)
    return document


def trajectory(directory, root, run):
    document = fixture(directory, True)
    run(root, 1, document, True)
    for change in [
        dict(Epoch=1),
        dict(Epoch=float("inf")),
        dict(Frame=9007199254741010),
        dict(ProperTime=1),
        dict(Motion="Static"),
        dict(Forward=[-0.2, -0.2, 0, 0]),
    ]:
        broken = copy.deepcopy(document)
        broken["ScreenTiles"]["Camera"]["Trajectory"]["Events"][-1].update(
            change
        )
        run(root, 1, broken, True, False)
    broken = copy.deepcopy(document)
    broken["ScreenTiles"]["Parallelization"][
        "Generation"
    ] = 18446744073709551614
    run(root, 1, broken, True, False)
    broken = copy.deepcopy(document)
    timeline = broken["ScreenTiles"]["Camera"]["Trajectory"]
    timeline["ClockOrigin"] = "start"
    run(root, 1, broken, True, False)
    del timeline["ClockOrigin"]
    last = timeline["Events"][-1]
    last["ProperTime"] = last.pop("Epoch")
    run(root, 1, broken, True, False)
    events = document["ScreenTiles"]["Camera"]["Trajectory"]["Events"]
    first = events[0]["Frame"]

    def deck_for(indices, single=False, slots=1):
        cfg = copy.deepcopy(document)
        settings = cfg["ScreenTiles"]
        current = settings["Camera"]["Trajectory"]
        settings["Parallelization"]["WriterSlots"] = slots
        current["Events"] = [
            dict(events[i % 3], Epoch=i, Frame=first + i) for i in indices
        ]
        if single:
            camera = settings["Camera"]
            camera["Observer"] = camera.pop("Trajectory")["Events"][0]
        return cfg

    def frames(d):
        return sorted(p.parent for p in d.rglob("frame.h5"))

    controls = []
    for i in range(16):
        folder = root / f"single{i}"
        run(folder, 1, deck_for([i], True))
        (path,) = frames(folder)
        controls.append(decode(path, frame=first + i))
    # Use the still camera and frame numbers with dispatch denied.
    short = deck_for(range(3))
    for i, event in enumerate(
        short["ScreenTiles"]["Camera"]["Trajectory"]["Events"]
    ):
        event["Frame"] = i
    folder = root / "short"
    log = run(folder, 1, short)
    for i in range(3):
        relative = f"images/front/frame-{i:06d}/frame.h5"
        check(log.count(f"IMAGE_MANIFEST,{relative}\n") == 1)
        decode(folder / relative, frame=i)
    for count, pes, slots in [(1, 1, 1), (3, 2, 1), (16, 4, 2)]:
        folder = root / f"sequence{count}"
        log = run(folder, pes, deck_for(range(count), slots=slots))
        ordered = [
            line.split(",")[:2]
            for line in log.splitlines()
            if line.startswith(("IMAGE_PUBLISHED,", "FRAME_DRAIN,"))
        ]
        check(
            ordered
            == [
                record
                for i in range(count)
                for record in (
                    ["IMAGE_PUBLISHED", str(9711 + i)],
                    ["FRAME_DRAIN", str(first + i)],
                )
            ]
        )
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
    frame = small["ScreenTiles"]
    frame["Camera"]["Resolution"] = [6, 5]
    frame["Refinement"]["SharedSamples"] = dict(Count=0)
    timeline = frame["Camera"]["Trajectory"]
    timeline["ClockOrigin"] = "test"
    timeline["TimedEvents"] = timeline.pop("Events")
    for i, event in enumerate(timeline["TimedEvents"]):
        event["ProperTime"] = 0.25 * i
    folder = root / "idle"
    run(folder, 4, small)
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
        broken["ScreenTiles"]["Camera"]["Trajectory"]["TimedEvents"][-1].update(
            change
        )
        run(root, 1, broken, True, False)
    mid = frames(root / "single1")[0].relative_to(root / "single1")
    occupied = root / "occupied"
    run(occupied, 1, deck_for([1], True))
    winner = occupied / mid / "frame.h5"
    saved = winner.read_bytes()
    log = run(occupied, 2, deck_for(range(3)), valid=False)
    check("output exists" in log and "START," not in log)
    check(frames(occupied) == [winner.parent] and winner.read_bytes() == saved)
    # Preflight rejects a blocked later event before the first dispatch.
    folder = root / "fault"
    blocked = folder / mid
    blocked.parent.mkdir(parents=True)
    blocked.write_bytes(b"blocked")
    log = run(folder, 2, deck_for(range(3)), valid=False)
    check(blocked.read_bytes() == b"blocked")
    check(not frames(folder))
    check("output exists" in log and "START," not in log)
    check("IMAGE_MANIFEST," not in log)


def exercise(launcher, exe, reader, directory, root):
    document = fixture(directory)
    # Check individual grants only on this private synthetic fixture.
    document["ScreenTiles"]["Output"]["Logging"] = "Comparison"
    max_pes = int(os.environ.get("SPECTRE_TEST_MAX_PES", "4"))
    check(max_pes >= 2)

    def run(folder, pes, options, parse=False, valid=True):
        folder.mkdir(exist_ok=True)
        cfg = options["ScreenTiles"]
        if "Mode" in cfg:
            check(cfg["Mode"] == 1)
        elif "PhysicalFrame" in cfg:
            check(cfg["PhysicalFrame"]["Execution"]["Action"] == "Synthetic")
        else:
            check(
                cfg.get("Diagnostic") == "Synthetic"
                or cfg.get("Task") == "Validate"
            )
        (folder / "input.yaml").write_text(
            "Executable: ScreenTiles\n---\n" + yaml.safe_dump(options)
        )
        pes = min(pes, max_pes)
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
        log = launch(command, folder, valid)
        check("REQUEST_SOLVE" not in log and "\nCOMMIT," not in log)
        if parse:
            check("START," not in log)
        return log

    run(root, 1, document, True)
    trajectory(directory, root, run)
    for name in (
        "ScreenCompact",
        "ScreenGrouped",
        "ScreenPerspective",
        "ScreenTiles",
    ):
        legacy = load(directory, f"Diagnostics/{name}.yaml")
        for mode in (None, "Quiet", "Comparison"):
            if mode:
                legacy["ScreenTiles"]["Logging"] = mode
            log = run(root / f"{name}-{mode}", 1, legacy)
            check("VALID," in log)
            for tag in ("TILE,", "FLOW,"):
                check((tag in log) == (mode == "Comparison"))
            if name == "ScreenGrouped":
                check(("GROUP_VERIFIED," in log) == (mode == "Comparison"))

    def changed(group, **kwargs):
        result = copy.deepcopy(document)
        result["ScreenTiles"][group].update(kwargs)
        return result

    for invalid in [
        changed("Parallelization", WriterSlots=0),
        changed("Parallelization", TileSide=33),
        changed("Output", Run="../invalid"),
        changed("Parallelization", RecoverFrom=1),
        changed("Output", ProperTime=1.0),
    ]:
        run(root, 1, invalid, True, False)
    validation = copy.deepcopy(document)
    del validation["ScreenTiles"]["Diagnostic"]
    validation["ScreenTiles"]["Task"] = "Validate"
    validation["ScreenTiles"]["Rendering"] = {
        "PredictedLightStorage": "Retain",
        "Backgrounds": [
            "UniformWhite",
            "CelestialDirection",
            "BlackWhiteCheckerboard",
            "AnalyticGalacticPlane",
        ],
    }
    validation["ScreenTiles"]["Output"]["Logging"] = "Quiet"
    check("IMAGE_PLAN" in run(root, 1, validation))
    check(not (root / "images").exists())
    grouped = root / "grouped"
    run(grouped, 1, load(directory, "Diagnostics/ScreenGrouped.yaml"))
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
    logical = Path("images/front/frame-9007199254741009")
    for pes, origin, offset in [
        (1, 0, 9007199254741009),
        (2, 9007199254741000, 9),
        (4, 9007199254741000, 9),
    ]:
        d = root / f"pe{pes}"
        case = changed("Parallelization", WriterSlots=min(pes, 2))
        case["ScreenTiles"]["Camera"]["Observer"]["Frame"] = origin + offset
        log = run(d, pes, case)
        check(
            log.count("IMAGE_PUBLISHED,") == 1
            and log.count("IMAGE_WAIT,") == 6
            and "IMAGE_DRAINED" in log
        )
        check(log.count(f"IMAGE_MANIFEST,{logical}/frame.h5\n") == 1)
        check(f"IMAGE_PATH,{logical}\n" in log)
        path = d / logical
        meta, pixels = decode(path / "frame.h5")
        check(
            meta["Choices"].tobytes() == proof
            and pixels.tobytes() == control.tobytes()
        )
        check(meta["HasProperTime"][0] == 0 and "ProperTime" not in meta)
        check(meta["Generation"][0] == 9711 and meta["CoordinateTime"][0] == 0)
        if pes == 1:
            expected = meta
            launch([reader, "repack", path, d / "sync"], d)
            other, repacked = decode(d / "sync")
            check(
                repacked.tobytes() == pixels.tobytes()
                and all(np.array_equal(expected[k], other[k]) for k in expected)
            )
            winner = (path / "frame.h5").read_bytes()
            fail = run(d, 1, changed("Parallelization", Attempt=2), valid=False)
            check(
                "IMAGE_PUBLISHED" not in fail
                and "output exists" in fail
                and "START," not in fail
            )
            check(winner == (path / "frame.h5").read_bytes())
        else:
            check(all(np.array_equal(expected[k], meta[k]) for k in expected))
    d = root / "pe2"
    for change in ({"Sequence": "next"}, {"Run": "other"}):
        failure = run(d, 2, changed("Output", **change), valid=False)
        check("output exists" in failure and "START," not in failure)
        check("IMAGE_MANIFEST," not in failure)
    run(d, 2, changed("Output", Camera="rear"))
    other, repacked = decode(d / "images/rear" / logical.name, "rear")
    check(other["CoordinateTime"][0] == 0)
    check(
        other["Choices"].tobytes() == proof
        and repacked.tobytes() == control.tobytes()
    )
    check(len(list(d.rglob("frame.h5"))) == 2)
    large = changed("Camera", Resolution=[57, 51])
    cfg = large["ScreenTiles"]
    cfg["Refinement"]["SharedSamples"]["Fraction"] = [1, 1]
    camera = cfg["Camera"]
    event = camera.pop("Observer")
    for key in ("Motion", "LookAt", "Up"):
        del event[key]
    # Explicit tetrad of the asymmetric static control.
    event.update(
        ProperTime=2.5,
        FourVelocity=[1.118033988749895, 0, 0, 0],
        Forward=[
            -0.22271770159368703,
            -0.89087080637474791,
            0.089087080637474794,
            0,
        ],
        Top=[0, 0, 0, 1],
        Right=[
            0.019920476822239894,
            0.079681907288959575,
            0.99602384111199471,
            0,
        ],
    )
    camera["Trajectory"] = dict(ClockOrigin="start", TimedEvents=[event])
    log = run(root, 4, large)
    meta, pixels = decode(root / logical)
    check(len(meta["Owners"]) == 72 and meta["Choices"][57 * 51 :].any())
    check(meta["ProperTime"][0] == 2.5 and meta["ClockOrigin"][0] == b"start")
    check(log.count("IMAGE_WAIT,") == 72)
    print(
        "Verified multi-PE publication, collision, proof, synchronous repack"
        " and 72 tiles."
    )


if __name__ == "__main__":
    with workspace() as d:
        exercise(*sys.argv[1:], Path(d))
