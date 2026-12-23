# Distributed under the MIT License.
# See LICENSE.txt for details.
import shutil
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(exist_ok=False)
for fn in [
    "KerrJet.hpp",
    "Stages.inc",
    "Pair.inc",
    "Dispatch.inc",
    "opt.py",
    "check.py",
    "oracle.py",
]:
    shutil.copyfile(Path(__file__).parent / fn, out / fn)
src = Path("src/ParallelAlgorithms/RayTracer")
f = (src / "IntegrateRay.cpp").read_text()
a = f.index("  using OdeState")
b = f.index("  const double end_time", a)
f = (
    f[:a]
    + "  auto stepper=controller<State>(options.abs_tol,options.rel_tol);\n"
    + f[b:]
)
f = f.replace("namespace {\n// RHS", '#include "Pair.inc"\nnamespace {\n// RHS')
f = f.replace(
    "namespace ray_tracing::RayTracer_detail {",
    '#include "KerrJet.hpp"\n#include <fstream>\nnamespace'
    " ray_tracing::RayTracer_detail {",
)
i = f.index("  const LightBeamEquation<")
# Borrow the same solve-local hints as the production numerical callback.
dispatch = (out / "Dispatch.inc").read_text()
old = "numeric{&background_spacetime, st}"
if dispatch.count(old) != 1:
    raise ValueError("Expected one numerical Kerr callback")
dispatch = dispatch.replace(
    old,
    "numeric{&background_spacetime, st, make_not_null(&block_order), "
    "make_not_null(&side_block_orders)}",
)
f = f[:i] + dispatch + f[i:]
(out / "IntegrateRay.cpp").write_text(f)
f = (
    (src / "LightBeams.cpp")
    .read_text()
    .replace(
        "namespace ray_tracing {",
        "namespace ray_tracing {\nnamespace RayTracer_detail {void"
        " set_beam_index(size_t);}",
        1,
    )
    .replace(
        "            ray_status = integrate_light_beam",
        "            RayTracer_detail::set_beam_index(p);\n           "
        " ray_status = integrate_light_beam",
    )
)
(out / "LightBeams.cpp").write_text(f)
