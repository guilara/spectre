<!-- Distributed under the MIT License. -->
<!-- See LICENSE.txt for details. -->

# Stationary Kerr beam comparison

These opt-in diagnostics target a centered, unboosted Kerr hole with unit mass,
spin (0, 0, 0.999) and column length scale 100. The generator starts from the
current RayTracer sources. It produces private translation units in a new
build directory. Only the generated binding understands the research modes.
The installed RayTracer and its caches stay separate.

Use the configured Ninja and GCC build from the SpECTRE checkout.

```bash
P=build-kokkos/bin/python-spectre
cmake --build build-kokkos --target PyRayTracer PyInformer cli \
  Test_RayTracerResearch
"$P" support/BeamVariation/generate.py build-variation
"$P" build-variation/opt.py
"$P" build-variation/oracle.py
ctest --test-dir build-kokkos --output-on-failure \
  -R 'RayTracer\.(CommonStages|KerrVariation)$|Python\.BeamVariation$'
```

The oracle only evaluates local rates. The generator expects the configured
CMake command structure and a fresh output directory. The original research
archive holds the precise generated sources and binary fingerprints used in
the comparison. The packaged generator adds setup checks.

Use the private binding only through an isolated study process. Load it as
`spectre.RayTracer._Pybindings` before importing the ray tracer. A single
writer configures each batch before launching its parallel loop.

* `BEAM_MODE` selects N for the original numerical columns or V for analytic
  variation. NP and VP add a passenger of the opposite type. The first letter
  selects the controller. Omit the variable to use the standard column RHS.
* `BEAM_ETA` supplies the numerical step scale when a stencil is present. For
  V alone the loader passes a placeholder, which the analytic RHS ignores.
* `BEAM_PATH` must point to a fresh private directory per batch. Each sample
  writes a binary file by zero-based batch position. Use a manifest and
  exclusive reservation before any live launch. Never use the base tracer
  metadata alone to identify a record. Include the build, formulation,
  version, role, tolerance, actual stencil scale and full launch identity.
  The private wrapper inherits the base schema. Do not write its output to a
  production beam file or cache.

Each audit file stores native doubles. The first ten are attempted steps,
accepted steps, passenger failures on accepted steps, minimum accepted step,
accepted maxima in the central, first and second blocks, instrumented RHS
calls, maximum passenger error and crossing time. A zero call counter in N
alone means unavailable. Crossing time is zero without an event. Next come
21 physical launch entries and seven central rates. Each terminal seven-entry
block is followed by its null residual. The order is center, driver columns,
then passenger columns when present. For a capture these are termination
states. They cannot supply a sky observation.

Paired files then store one row per accepted step. The first four values
are signed step duration, driver error, passenger error and zero-based
controlling index. The other 35 values are the scaled state at step start.
The central block is shared throughout the Runge–Kutta stages. Both column
sets evolve independently. Only the 21 driver components control acceptance.

For publications cite SpECTRE and follow the
[publication policy](../../docs/PublicationPolicy.md).
