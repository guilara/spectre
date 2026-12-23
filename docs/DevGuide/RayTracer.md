\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond
# Host ray tracing {#ray_tracer_host_api}

Link RayTracer with Kokkos enabled. Initialize the runtime once and keep
it alive until all sessions and views are destroyed. Submit one batch at
a time. The host loop can use several workers within a submission.

## Ordinary frames

Use `ray_tracing::trace_frame` from
`ParallelAlgorithms/RayTracer/RayTracer.hpp`. The functor constructor and
call operator are defined in the implementation file. External template
instantiation is not a supported way to allocate or inspect a frame.
Given mutable BackgroundSpacetime and RaySource references, TraceOptions
and a valid zero-based frame and rank, keep the views at the call site.

```cpp
using namespace ray_tracing;
const auto [first, count] =
    partition_ranks(source.num_rays(frame), rank, ranks);
RayResults results("results", count);
RayStatuses statuses("statuses", count);
std::optional<RayTraces> history;
if (options.num_output_steps > 0) {
  history.emplace("history", count, options.num_output_steps);
}
trace_frame(results, statuses, history, make_not_null(&background),
            make_not_null(&source), frame, rank, ranks, options);
```

For local row i, the global ray ID is first + i. For an empty rank, keep
the same history rule with zero rows. The four functor accessors correspond
to these caller-side expressions.

| Accessor | Caller expression | Meaning |
|---|---|---|
| num_rays() | results.extent(0) | Local count |
| ray_results() | `results(i, j)` | Final state variable j |
| ray_statuses() | statuses(i) | Inspect termination before using the state |
| ray_traces() | `(*history)(i, step, j)` | State variable j at step |

Check `history.has_value()` before reading a history sample. Each sample
and final state stores seven variables in order, starting with position,
then normalized covariant momentum and finally log energy change.

Keep a managed view handle to retain storage. A reference to a functor
member lasts only as long as the functor. View copies share data.

In Python, given a configured background and camera after initialization,

```python
import spectre.RayTracer as rt

state, status = rt.trace_frame(background, camera, frame=0, rank=0, num_ranks=1)
```

The two arrays own their data, with shapes (count, 7) and (count,) and
types float64 and C int. Use num_output_steps and the output file and
subfile arguments to save history. The tuple always has two elements.
A radius escape by itself does not establish a target-sphere crossing.

## Batches and reuse

See docs/TraceSession.md for complete camera and session examples.
The module functions trace_reference_rays, trace_reference_beams and
trace_light_beams return a ray dictionary and two kinds of beam lists,
respectively. Module functions trace_beams and execute_beam_request return
(table, metadata). A TraceSession returns an owning dictionary from each
trace_rays or trace_beams call and exposes metadata separately.

Pass contiguous global parent indices and sample IDs (uintp vectors)
with float64 offsets (N, 2) in pixels from the parent center, positive
right and down. Partition and join on the caller side. Keep each
(parent, ID) unique per batch. Empty batches are valid. For cache reuse
check CacheReusable, the matching ray or beam key and both exact offsets.
A session retains capacity and performs no cross-call deduplication.
Do not overlap numerical background reloads and queries.

Check row status for recoverable failures. On a propagated worker
exception discard the entire batch. Workers finish before propagation.
Python overload mismatches raise TypeError, invalid_argument maps to
ValueError and an uncaught std::runtime_error maps to RuntimeError.
Use help() for keyword names and defaults. In particular, pass the C8
grid arguments positionally, as in `rt.C8(1, 1, False, 0.5)`.

## Directions, derivatives and diffuse light

A visible ordinary direction can survive a failed tangent solve. Require
valid tangent status before using angular derivatives. For source direction
n and oriented orthonormal source basis B, the two columns of S are
direction derivatives per camera radian. Angular J is the projection
of S onto B. A maps pixel increments to camera angles in radians.
The pixel derivative in B is JA. In the ReadBeams fixture n points along
positive z and B is (x, y). The rows of J are (2, 1) and (0, -3).
The rows of A are (2, 3) and (5, 7). The determinants of J, A and JA
are -6, -1 and +6 respectively. Only the last two include pixel area
in the denominator. Preserve the stored angular determinant.

For the fixed mesh, use continuous coordinates from the upper left corner.
Focal length is in image widths. Divide Geometry::pixel_columns by width
for per-pixel columns. Only approved patches supply diffuse interpolation.
Send missing, withheld and conflicting samples to ordinary fallback.
Keep unresolved samples distinct from capture. See docs/BeamReconstruction.md
and docs/DiffuseFiltering.md for face ordering, C8 keys, row halos and
filter outputs. Diffuse acceptance gives no guarantee of parity, point
source magnification, critical curve completeness or filter convergence.

## Python packages and dependencies

The default installation includes both production and research code.

| Package under `spectre` | Responsibility |
|---|---|
| RayTracer | Native bindings, sessions, requests and ReadBeams |
| Visualization.RenderBlackHole | Public renderer and command |
| Visualization.RenderBeams | Geometry replay and footprint rendering |
| Visualization.BeamRefinement | Supported planning, staging and resume |
| Visualization.Research | Opt-in studies and diagnostic commands |

Production modules may use each other and shared numerical primitives.
Keep all imports of studies, including local and optional imports, out of
that code. Research can import production. The adaptive research builder
remains separate from supported refinement and fixed screen evaluation.
Shared C8 sampling and diffuse filtering remain opt-in. Direct loading of
ReadBeams.py requires NumPy and h5py. Normal package imports still require
the configured native extension.

For new study code, use the canonical import

```python
from spectre.Visualization.Research import BeamValidation
```

The old `from spectre.Visualization import BeamValidation` resolves to
the same module, including private helpers. Existing studies keep their
original imports for source reproducibility. The canonical module owns
the implementation, file path and new pickle names. Use its file for
source provenance. A compatibility entry point has different bytes.

The CLI loads studies on explicit command or command help requests.
The commands are `validate-beams`, `compare-beam-neighbors`,
`calibrate-beam-refinement` and `study-beam-repair`. General help lists
them without importing their implementations.

Add production helpers to their owning module or its Python CMake list.
Place studies in `src/Visualization/Python/Research` and register them
in its CMake list. Mirror the module under `tests/Unit/Visualization/Python`
with a Test_ file in the corresponding directory and register the test.
Update the study inventory in Test_BeamBoundaryImports.py. Only existing
legacy imports need compatibility files. Keep production fixtures
independent of studies.

A staged copy without the study package and compatibility files can
exercise production workflows in isolation. This check does not provide
a separate installation option or remove native runtime requirements.
