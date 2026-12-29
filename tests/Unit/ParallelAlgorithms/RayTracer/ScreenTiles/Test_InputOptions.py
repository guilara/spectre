# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Compare the native and historical ScreenTiles inputs without integrations."""

import copy
import sys
import tempfile
from pathlib import Path

import h5py
import yaml
from Test_ImageTransport import check, decode, launch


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


def exercise(launcher, exe, reader, directory, root):
    def load(name):
        return list(
            yaml.safe_load_all(
                (Path(directory) / f"Screen{name}.yaml").read_text()
            )
        )[1]

    def run(folder, data, pes=1, valid=True):
        cfg = data["ScreenTiles"]
        action = cfg.get("PhysicalFrame", {}).get("Execution", {}).get("Action")
        check(
            (action or cfg.get("Task") or cfg.get("Diagnostic"))
            in ("Synthetic", "Validate")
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
        (folder / "result.log").write_text(log)
        check("REQUEST_SOLVE" not in log and "\nCOMMIT," not in log)
        return log

    def frames(folder):
        return sorted(p.parent for p in folder.rglob("frame.h5"))

    first = 9007199254741009
    new = load("SelfTest")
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
    cfg = new["ScreenTiles"]
    cfg["Parallelization"] = dict(TileSide=7, Generation=9711)
    camera = cfg["Camera"]
    camera["Observer"].update(Frame=first, LookAt=[0, 1, 0])
    cfg["Output"].update(Directory="images", Run="demo", Sequence="preview")
    for count, name in [(1, "Hdf5"), (3, "Trajectory")]:
        old = load(name)
        if count == 3:
            del camera["Observer"]
            camera["Trajectory"] = copy.deepcopy(
                old["ScreenTiles"]["PhysicalFrame"]["Trajectory"]
            )
            for event in camera["Trajectory"]["Events"]:
                del event["Motion"]
        ref, dest = root / name, root / ("new" + name)
        run(ref, old)
        log = run(dest, new, 2)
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
    # The old path still relies on the writer's own exclusive checks.
    late = root / "writer"
    (late / middle).mkdir(parents=True)
    (late / middle / "attempt-1").write_bytes(b"blocked")
    log = run(late, old, 2, False)
    check(f"FRAME_FAILED,{first+1}" in log and len(frames(late)) == 1)
    check("IMAGE_OPEN,9713" not in log)

    validation = copy.deepcopy(new)
    settings = validation["ScreenTiles"]
    del settings["Diagnostic"]
    settings["Task"] = "Validate"
    settings["Parallelization"]["PlanningWorkers"] = 2
    check("IMAGE_PLAN" in run(root / "validate", validation))
    check(not (root / "validate/images").exists())
    check("IMAGE_PLAN" in run(root / "attempt-1", validation))
    check(not frames(root / "attempt-1"))

    camera["Trajectory"]["Events"] = camera["Trajectory"]["Events"][:1]
    camera["Resolution"] = [39, 23]
    small, large = root / "seven", root / "default"
    run(small, new, 2)
    del cfg["Parallelization"]["TileSide"]
    log = run(large, new, 2)
    check("TileSide=32" in log and "N=8685 K=868" in log)
    compare(frames(small)[0], frames(large)[0], first, True)
    print(
        "Verified legacy parity, preflight, writer rejection, validation and"
        " partial tiles"
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        exercise(*sys.argv[1:], Path(directory))
