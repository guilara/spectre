# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Build a private accelerated binding from the configured CMake commands."""

import shlex
import subprocess
from pathlib import Path

out = Path(__file__).resolve().parent / "binding"
out.mkdir()
build = Path("build-kokkos")
commands = subprocess.check_output(
    ["ninja", "-C", str(build), "-t", "commands", "PyRayTracer"], text=True
).splitlines()
objects = []


def run(args):
    print(shlex.join(args), flush=True)
    subprocess.run(args, cwd=build, check=True)


for name in [
    "GeodesicEquation",
    "KerrSchild",
    "DerivativeSpatialMetric",
    "RaiseOrLowerIndex",
    "Christoffel",
    "IntegrateRay",
    "LightBeams",
]:
    (cmd,) = [
        x
        for x in commands
        if "GeneralizedHarmonic" not in x
        and x.endswith("/" + name + ".cpp")
        and " -c " in x
    ]
    args = shlex.split(cmd)
    obj = str(out / (name + ".o"))
    objects.append(obj)
    if name in ["IntegrateRay", "LightBeams"]:
        args[-1] = str(out.parent / (name + ".cpp"))
    run(
        args[args.index("/usr/bin/c++") : args.index("-MD")]
        + [
            "-O3",
            "-g0",
            "-ffp-contract=off",
            "-Wno-invalid-pch",
            "-o",
            obj,
            "-c",
            args[-1],
        ]
    )
target = "bin/python/spectre/RayTracer/_Pybindings.so"
(link,) = [shlex.split(x) for x in commands if " -o " + target + " " in x]
args = link[link.index("/usr/bin/c++") :]
args = args[: args.index("&&")]
args[args.index(target)] = str(out / "_Pybindings.so")
ix = args.index("lib/libRayTracer.a")
run(args[:ix] + objects + args[ix:])
