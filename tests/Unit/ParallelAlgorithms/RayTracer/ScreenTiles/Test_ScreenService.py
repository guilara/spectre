# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Exercise the isolated nonmigrating writer and verify both cameras."""

import subprocess
import sys
import tempfile
from pathlib import Path

from Test_ScreenImage import BASE, check, run, verify


def exercise(launcher, driver, reader, root, pes, mode):
    log = subprocess.run(
        [launcher, "++local", f"+p{pes}", driver, root, mode],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=30,
        text=True,
    )
    print(log.stdout, flush=True)
    check(log.returncode == 0 and f"TOPOLOGY {pes} 1 " in log.stdout)
    check(f"DRAIN {mode} " in log.stdout)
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
    with tempfile.TemporaryDirectory() as d:
        for pes, mode in [
            (1, "ok"),
            (2, "ok"),
            (2, "timeout"),
            (2, "forge"),
            (2, "zero"),
            (2, "early"),
            (2, "stale"),
            (2, "after"),
            (2, "seal"),
            (2, "publish"),
        ]:
            exercise(*sys.argv[1:], Path(d) / f"{pes}-{mode}", pes, mode)
