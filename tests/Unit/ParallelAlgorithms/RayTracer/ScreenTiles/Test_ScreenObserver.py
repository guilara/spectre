# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Verify the real reduction writer and time separate lock probes."""

import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
from Test_ScreenImage import BASE, check, run, verify


def exercise(launcher, driver, reader, root):
    deck = root / "probe.yaml"
    deck.write_text(
        "---\n---\nResourceInfo:\n  AvoidGlobalProc0: false\nObservers:\n "
        " VolumeFileName: Vol\n  ReductionFileName: Red\n"
    )
    log = subprocess.run(
        [launcher, "++local", "+p4", driver, "--input-file", deck],
        cwd=root,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=45,
    )
    print(log.stdout, flush=True)
    check(log.returncode == 0 and log.stdout.count("OBSERVER DONE ") == 1)
    sections = []
    rows = []
    for line in log.stdout.splitlines():
        if line.startswith("SECTION "):
            _, kind, a, b, c = line.split()
            sections.append((float(b), float(c), int(kind), float(a)))
        if line.startswith("ROW "):
            rows.append(tuple(map(float, line.split()[2:])))
    sections.sort()
    (cancel,) = [
        float(line.split()[1])
        for line in log.stdout.splitlines()
        if line.startswith("CANCEL ")
    ]
    check(any(b < cancel < c and kind for b, c, kind, _ in sections))
    check((root / "case0" / f"attempt-{BASE}" / "pending.h5").is_dir())
    check(len(rows) == 24 and sum(x[2] for x in sections) == 21)
    check(all(x[1] <= y[0] for x, y in zip(sections, sections[1:])))
    for kind in [0, 1]:
        check(
            any(
                x[2] == kind and x[0] < y[3] < x[1] and y[2] != kind
                for x in sections
                for y in sections
            )
        )
    check(any(a < y[1] and b > y[0] for a, b in rows for y in sections if y[2]))
    with h5py.File(root / "Red.h5") as f:
        v = np.arange(24)
        np.testing.assert_array_equal(
            f["Probe.dat"][:], np.column_stack([v, v * v])
        )
    for i in [0, 1]:
        check(not (root / f"case{i}" / "frame.h5").exists())
    run(reader, "read", root / "case2")
    verify(root / "case2", 32, 1, BASE + 2, 1)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        exercise(*sys.argv[1:], Path(d))
