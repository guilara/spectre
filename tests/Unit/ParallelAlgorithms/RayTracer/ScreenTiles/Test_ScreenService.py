# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Exercise the isolated nonmigrating writer and verify both cameras."""

import os
import sys
from pathlib import Path

from ScreenTestLog import capture, workspace
from Test_ScreenImage import BASE, check, run, verify


def exercise(launcher, driver, reader, root, pes, mode):
    log = capture(
        [launcher, "++local", f"+p{pes}", driver, root, mode],
        trace=True,
        timeout=30,
    )
    check(log.returncode == 0 and f"TOPOLOGY {pes} 1 " in log.stdout)
    check(f"DRAIN {mode} " in log.stdout)
    if mode in ("single", "multi"):
        peaks = [
            list(map(int, line.split()[1:]))
            for line in log.stdout.splitlines()
            if line.startswith("PEAK ")
        ]
        check(len(peaks) == 5 and log.stdout.count("STALE ") == 9)
        check(max(x[2] for x in peaks) == (1 if mode == "single" else 2))
        check(max(x[3] for x in peaks) > 0)
        check(not (root / "forged").exists())
        check(log.stdout.count("WAIT ") == 212)
        for wave in range(2):
            for lane, (name, side, k) in enumerate(
                [("left", 32, 1), ("right", 7, 3), ("middle", 7, 1)]
            ):
                path = root / f"{name}{wave}"
                if wave == 0 and lane == 2:
                    check((path / "frame.h5").is_dir())
                    continue
                run(reader, "read" if wave == 0 else "next", path)
                verify(
                    path,
                    side,
                    k,
                    BASE + lane + wave * 10,
                    1,
                    name.encode(),
                    BASE + 1 + wave,
                    b"following" if wave else b"pair",
                )
        return
    if mode == "ok":
        check(
            "LANE 0 6 26624 " in log.stdout and "LANE 1 50 2058 " in log.stdout
        )
        check(f"DRAIN ok 118 {0 if pes==1 else 12} " in log.stdout)
    for name, side, k in [("left", 32, 1), ("right", 7, 3)]:
        path = root / name
        if mode == "ok":
            run(reader, "read", path)
            verify(path, side, k, BASE + k // 2, 1)
        else:
            check(not (path / "frame.h5").exists())


if __name__ == "__main__":
    with workspace() as d:
        max_pes = int(os.environ.get("SPECTRE_TEST_MAX_PES", "4"))
        check(max_pes >= 2)
        for pes, mode in [
            (1, "ok"),
            (2, "ok"),
            (4, "single"),
            (4, "multi"),
            (2, "pressure"),
            (2, "timeout"),
            (2, "forge"),
            (2, "zero"),
            (2, "early"),
            (2, "stale"),
            (2, "after"),
            (2, "seal"),
            (2, "publish"),
        ]:
            pes = min(pes, max_pes)
            exercise(*sys.argv[1:], Path(d) / f"{pes}-{mode}", pes, mode)
        print("Verified writer service across 13 cases")
