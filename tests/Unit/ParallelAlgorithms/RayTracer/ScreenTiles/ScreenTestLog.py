# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Keep child evidence on failure without flooding verbose CTest."""

import os
import shutil
import subprocess
import tempfile
import traceback
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def workspace():
    global logs, latest
    latest = None
    logs = Path(tempfile.mkdtemp(prefix="screen-test-"))
    case = logs / "case"
    case.mkdir()
    try:
        yield case
    except Exception:
        trace = traceback.format_exc()
        (logs / "failure.txt").write_text(trace)
        excerpt = ""
        if latest:
            with latest.open("rb") as stream:
                stream.seek(max(0, latest.stat().st_size - 768))
                excerpt = stream.read().decode(errors="replace")
        raise RuntimeError(
            f"{trace[-900:]}\nLast child output\n{excerpt}\n"
            f"Full evidence in {logs}"
        ) from None
    else:
        shutil.rmtree(logs)


@contextmanager
def artifact(command):
    global latest
    with tempfile.NamedTemporaryFile(
        dir=logs, suffix=".log", delete=False
    ) as stream:
        latest = Path(stream.name)
        stream.write(f"{command}\n".encode())
        stream.flush()
        yield stream


def capture(command, *, cwd=None, timeout=None, trace=False):
    env = os.environ.copy()
    if trace:
        env["SPECTRE_TEST_SCREEN_TRACE"] = "1"
    with artifact(command) as stream:
        start = stream.tell()
        result = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            stdout=stream,
            stderr=subprocess.STDOUT,
            timeout=timeout,
        )
        stream.seek(start)
        result.stdout = stream.read().decode(errors="replace")
        return result
