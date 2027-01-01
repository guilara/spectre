# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Compare ScreenTiles layouts without integrations."""

import copy
import fcntl
import os
import sys
from pathlib import Path
from unittest.mock import patch

import h5py
import yaml
from ScreenTestLog import workspace
from Test_ImageTransport import check, decode, fixture, launch, load


def compare(left, right, frame, different_layout=False):
    # decode checks coverage, per-tile checksums and exact synthetic cause
    # masks. Its 14 columns include all remaining pixel fields.
    a, pixels = decode(left, frame=frame)
    b, other = decode(right, frame=frame)
    check(pixels.tobytes() == other.tobytes())
    check(a.keys() == b.keys())
    changed = {k for k in a if a[k].tobytes() != b[k].tobytes()}
    if different_layout:
        check(
            changed
            == {"TileSide", "Tiles", "Owners", "Packs", "ManifestChecksum"}
        )
        check(pixels.shape == (23, 39, 14))
    else:
        check(not changed)
        with (
            h5py.File(left / "attempt-1/pack-0.h5") as original,
            h5py.File(right / "attempt-1/pack-0.h5") as new,
        ):
            check(original.keys() == new.keys())
            for key in original:
                check(original[key][:].tobytes() == new[key][:].tobytes())


def inspect_interruption(launcher, exe, directory, root):
    prior = root / "prior"
    store = root / "snapshot"
    prior.mkdir()
    store.mkdir()
    pending = store / "manifest.pending"
    pending.write_bytes(b"unpublished")
    deck = Path(directory) / "ScreenStill.yaml"
    cmd = [launcher, "++local", "+p1", exe, "--input-file", str(deck)]
    cmd.append("--check-options")
    env = {
        "SPECTRE_SCREEN_INSPECT": str(store),
        "SPECTRE_SCREEN_PRIOR": str(prior),
    }
    with patch.dict(os.environ, env):
        check("RECOVERY,Unpublished,None" in launch(cmd, root))
        for path in (store, prior):
            fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                log = launch(cmd, root, valid=False)
                check("Directory busy or inaccessible" in log)
            finally:
                os.close(fd)
        (store / "rays-manifest").write_bytes(b"orphan")
        check("orphan Rays child" in launch(cmd, root, valid=False))
    check(pending.read_bytes() == b"unpublished")
    check(not list(prior.iterdir()))


def exercise(launcher, exe, reader, directory, root):
    if sys.platform.startswith("linux"):
        inspect_interruption(launcher, exe, directory, root)

    def run(folder, data, pes=1, valid=True):
        cfg = data["ScreenTiles"]
        check(
            cfg.get("Diagnostic") == "Synthetic"
            or cfg.get("Task") == "Validate"
        )
        folder.mkdir(exist_ok=True)
        (folder / "input.yaml").write_text(
            "Executable: ScreenTiles\n---\n" + yaml.safe_dump(data)
        )
        log = launch(
            [
                launcher,
                "++local",
                f"+p{pes}",
                exe,
                "--input-file",
                "input.yaml",
            ],
            folder,
            valid,
        )
        check("REQUEST_SOLVE" not in log and "\nCOMMIT," not in log)
        return log

    def frames(folder):
        return sorted(p.parent for p in folder.rglob("frame.h5"))

    first = 9007199254741009
    new = load(directory, "ScreenSelfTest.yaml")
    broken = copy.deepcopy(new)
    integration = broken["ScreenTiles"]["Integration"]
    integration["Lookbak"] = integration.pop("Lookback")
    folder = root / "typo"
    log = run(folder, broken, valid=False)
    lines = (folder / "input.yaml").read_text().splitlines()
    line = next(i for i, text in enumerate(lines, 1) if "Lookbak:" in text)
    check(
        f"At line {line} column" in log
        and "While parsing option Integration" in log
    )
    check("START," not in log and not frames(folder))
    for name, spin, observer in [
        (
            "Static",
            0,
            dict(
                Position=[10, 0, 0],
                Motion="Static",
                LookAt=[0, 1, 0],
                Up=[0, 0, 1],
            ),
        ),
        (
            "Orbit",
            0.999,
            dict(
                Position=[3, 0, 0],
                Motion="Prograde",
                LookAt=[0, 0, 0],
                Up=[0, 0, 1],
            ),
        ),
        (
            "Infall",
            0,
            dict(
                Position=[2, 0, 0],
                FourVelocity=[1.5, -1, 0, 0],
                Forward=[0.5, -1, 0, 0],
                Top=[0, 0, 0, 1],
                Right=[0, 0, 1, 0],
            ),
        ),
    ]:
        plan = copy.deepcopy(new)
        cfg = plan["ScreenTiles"]
        del cfg["Diagnostic"]
        cfg["Task"] = "Validate"
        cfg["Rendering"] = {
            "PredictedLightStorage": "Retain",
            "Backgrounds": [
                "UniformWhite",
                "CelestialDirection",
                "BlackWhiteCheckerboard",
                "AnalyticGalacticPlane",
            ],
        }
        cfg["Output"]["Logging"] = "Quiet"
        cfg["Background"]["KerrSchild"]["SpinZ"] = spin
        cfg["Camera"] = dict(
            Projection="FullSphere",
            Resolution=[34, 19],
            Observer=dict(Frame=0, Epoch=0, **observer),
        )
        cfg["Parallelization"] = dict(TileSide=16)
        log = run(root / name, plan)
        check(
            "N=5168 K=516" in log
            and "IMAGE_PLAN" in log
            and not frames(root / name)
        )

    for count, name in [(1, "Single"), (3, "Sequence")]:
        new = fixture(directory, count == 3)
        cfg = new["ScreenTiles"]
        camera = cfg["Camera"]
        ref, dest = root / name, root / ("new" + name)
        verbose = copy.deepcopy(new)
        verbose["ScreenTiles"]["Output"]["Logging"] = "Comparison"
        comparison = run(ref, verbose)
        muted = copy.deepcopy(new)
        muted["ScreenTiles"]["Output"]["Logging"] = "Quiet"
        silent = root / ("quiet" + name)
        quiet = run(silent, muted)
        log = run(dest, new, 2)
        check("Logging=Quiet" in log)
        for tag in (
            "RUN",
            "RECEIPT",
            "IMAGE_WAIT",
            "DIRTY",
            "EXTERIOR",
            "SUBSET",
            "ACK",
            "TILE",
        ):
            check(tag + "," in comparison)
            check(all(tag + "," not in text for text in (quiet, log)))

        def summaries(text):
            return [
                line.rsplit(",", 1)[0]
                for line in text.splitlines()
                if line.startswith(("IMAGE_CHECKED,", "CUTOFF,"))
            ]

        check(len(summaries(quiet)) == 2 * count)
        check(summaries(quiet) == summaries(comparison))
        check(
            quiet.count("IMAGE_PUBLISHED,") == count
            and "IMAGE_DRAINED" in quiet
        )
        check(len(frames(silent)) == count)
        for text in (quiet, comparison):
            check(text.splitlines().count("SOLVER_STARTS,0,0") == 1)
            check(
                [
                    line
                    for line in text.splitlines()
                    if line.startswith("IMAGE_MANIFEST,")
                ]
                == [
                    f"IMAGE_MANIFEST,images/front/frame-{first+i:06d}/frame.h5"
                    for i in range(count)
                ]
            )
        for i, (a, b) in enumerate(zip(frames(ref), frames(silent))):
            compare(a, b, first + i)
        check(summaries(log) == summaries(quiet))
        print(name, "verified default, Quiet and Comparison")
        check(log.count("ScreenTiles input v2") == 1)
        for field in (
            "SYNTHETIC NO INTEGRATIONS",
            "traced=22x15",
            "EligibleV1 Fraction 1/10",
            "Standard-v1",
            "EscapeRadius=None",
            "aggregate bytes=2147483648",
            "PlanningWorkers=Auto",
            "Diffuse-Synthetic-v1",
            "Attempt=1",
        ):
            check(field in log)
        check(len(frames(ref)) == len(frames(dest)) == count)
        for i, (a, b) in enumerate(zip(frames(ref), frames(dest))):
            check(a.relative_to(ref) == b.relative_to(dest))
            check(
                f"Frame={first+i} generation={9711+i} Epoch={i}"
                " ProperTime=absent"
                in log
            )
            check(f"path={b.relative_to(dest)}/frame.h5" in log)
            compare(a, b, first + i)
            copy_path = root / f"copy{name}{i}"
            launch([reader, "repack", b, copy_path], root)
            compare(b, copy_path, first + i)

    middle = frames(dest)[1].relative_to(dest)
    # A blocked second destination rejects the whole sequence at preflight.
    failure = root / "quiet-failure"
    blocked = failure / middle
    blocked.parent.mkdir(parents=True)
    blocked.write_bytes(b"blocked")
    log = run(failure, muted, valid=False)
    check("output exists" in log and "START," not in log)
    check("IMAGE_MANIFEST," not in log and not frames(failure))
    check(blocked.read_bytes() == b"blocked")
    for leaf in ("frame.h5", "attempt-1"):
        folder = root / leaf
        blocked = folder / middle / leaf
        blocked.parent.mkdir(parents=True)
        blocked.write_bytes(b"winner")
        log = run(folder, new, 2, False)
        check("output exists" in log and str(first + 1) in log)
        check("START," not in log and "IMAGE_OPEN," not in log)
        check(blocked.read_bytes() == b"winner")
        check(len(frames(folder)) == int(leaf == "frame.h5"))
    validation = copy.deepcopy(new)
    settings = validation["ScreenTiles"]
    del settings["Diagnostic"]
    settings["Task"] = "Validate"
    settings["Rendering"] = {
        "PredictedLightStorage": "Retain",
        "Backgrounds": [
            "UniformWhite",
            "CelestialDirection",
            "BlackWhiteCheckerboard",
            "AnalyticGalacticPlane",
        ],
    }
    settings["Output"]["Logging"] = "Quiet"
    settings["Parallelization"]["PlanningWorkers"] = 2
    check("IMAGE_PLAN" in run(root / "validate", validation))
    check(not (root / "validate/images").exists())
    check("IMAGE_PLAN" in run(root / "attempt-1", validation))
    check(not frames(root / "attempt-1"))

    settings["Output"]["Diagnostics"] = [
        dict(Fields=["Beam"], Every=dict(Interval=2, Offset=first)),
        dict(Fields=["Endpoints"], Frames=[first + 2, 0]),
    ]
    plan = run(root / "retention", validation)
    for i, mask in enumerate([1, 0, 5]):
        check(f"Retention id={first+i} mask={mask} " in plan)
    check("unmatchedInInput= 0" in plan)
    check(not frames(root / "retention"))

    camera["Trajectory"]["Events"] = camera["Trajectory"]["Events"][:1]
    camera["Resolution"] = [39, 23]
    small, large = root / "seven", root / "default"
    run(small, new, 2)
    del cfg["Parallelization"]["TileSide"]
    log = run(large, new, 2)
    check("TileSide=32" in log and "N=8685 K=868" in log)
    compare(frames(small)[0], frames(large)[0], first, True)
    print("Verified PE parity, preflight, validation and partial tiles")


if __name__ == "__main__":
    with workspace() as directory:
        exercise(*sys.argv[1:], Path(directory))
