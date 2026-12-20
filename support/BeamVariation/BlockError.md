<!-- Distributed under the MIT License. -->
<!-- See LICENSE.txt for details. -->

# Independent error budgets for Kerr beam diagnostics

Only the private study binding uses these files. For the exact frozen
experiment see the P7A.5d.2e report and its run directory. To inspect the
generated integration sources with the P7A.5d.2d archive available, use
a fresh output path in the checkout.

```bash
P=build-kokkos/bin/python-spectre
D=out/critical7a5d2d/run1
"$P" support/BeamVariation/blocks.py "$D" build-block-sources
```

The generator uses the archived IntegrateRay.cpp and Pair.inc. It keeps
the two tangent equations and replaces the earlier passenger machinery.
The output also needs the frozen KerrJet.hpp, LightBeams.cpp and opt.py
from that archive to build. Never replace the installed RayTracer library.

Use BlockSettings.resolve with exactly one of the following forms.

```python
from BlockSettings import resolve

geo = (1e-10, 1e-10)
beam = (1e-8, 1e-8)
uniform = resolve(uniform=geo)
split = resolve(blocks={"geo": geo, "beam": beam})
full = resolve(
    groups={
        "x": geo, "Pi": geo, "L": geo,
        "X": beam, "Q": beam, "U": beam,
    }
)
assert split == full
```

Each pair is absolute then relative in solver coordinates. Central x is
physical. Tangent X is divided by 100. Both columns use the same settings.
Use the first pair for the original scalar solver inputs and initial step.

The driver configures the binding before each batch with configure_blocks
and twelve contiguous doubles in the returned order. Require success
before calling the tracer. Set BEAM_MODE to NC or VC for the measured path
and BEAM_ETA to 1e-5. L as second letter selects the uniform Boost oracle,
T adds raw histories and S skips aggregate counters. This private build
requires explicit configuration. Use only the original centered unit
Kerr geometry, spin 0.999 along z, target radius 100 and duration 2000.

A single caller owns each batch of at most 72 launches and reads every
block_record before reconfiguration. An absent record is a failed batch.
The driver refuses to retry an incomplete reservation. Never identify a
result by the scalar input pair alone. Preserve the full resolved settings,
mode, build, geometry, role, batch identity and receipt with each record.
