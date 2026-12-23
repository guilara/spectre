\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond
# Persistent host ray tracing

Use `ray_tracing::TraceSession` to trace successive batches of displaced pixels
for one camera frame. Link the `RayTracer` target in a Kokkos-enabled build.
The ordinary method uses the seven-state coordinate-time integrator. The
tangent method uses the 21-state solver with numerical centered stencils.
Both call the same launch and propagation kernels as the corresponding
one-shot reference-ray and beam APIs.

## C++

This standalone example owns the runtime. In an application that already
initializes Kokkos, omit the scope guard.

```cpp
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"

int main(int argc, char** argv) {
  Kokkos::ScopeGuard runtime(argc, argv);
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Camera camera{{{0., 0., 0.}}, {{1., 0., 0.}}, {{0., 0., 1.}},
                PerspectiveProjection{{{60., 40.}}}, {{8, 6}}, true,
                0., 0., 1, 100.};
  LightBeamOptions beam{.target_radius = 20., .length_scale = 20.};
  TraceSession scene(flat, camera, 0, TraceOptions{}, beam);
  const std::vector<BeamSample> samples{{17, {{0.25, -0.5}}, 1001}};
  const auto rays = scene.trace_rays(samples);
  const auto beams = scene.trace_beams(samples);
  return rays.rays[0].crossed and
                 beams.beam_status(0) == LightBeamStatus::Valid
             ? 0
             : 1;
}
```

The session copies the camera and clones the background once. It initializes
the clone over the camera time bounds and constructs the observer tetrad
once. Construct a new session to change the scene, frame, solver or crossing
settings. The session never initializes or finalizes the native runtime.
Destroy all sessions and Kokkos views before finalizing Kokkos. Use sequential
calls on the host control thread. A per-session mutex protects the scratch
vectors. Do not rely on concurrent dispatch from multiple host threads.

### Worker failures and scratch lifetime

A single host submission may trace many rows in parallel. Finish background
initialization or reload before querying that background, and join all
queries before its next reload. In particular, overlapping numeric queries
with changes to time bounds or replacement of a fixed interpolator is unsafe.
The session mutex does not protect external scene data or runtime shutdown.

Each ordinary integration owns one interpolation search order. A centered
beam owns one for the center and four for the two signed offsets of each
column. The const ODE callback updates these private hints during stages and
retries. Restarting the center creates a fresh ordinary integration. No
search order survives the invocation or belongs to a worker thread.

Sources and backgrounds can signal a recoverable evaluation failure with
a plain `std::runtime_error`. Odeint step failures are also local to a row.
A missing central background value instead
gives `OutsideBackground`. A failed center has no usable crossing. A failed
stencil side can still yield a central crossing after restart. A derivative
readout exception leaves the solved center intact and clears derivative
data. Use the Jacobian only for `LightBeamStatus::Valid`.

Other exceptions, including system and invariant errors, propagate to the host
after the synchronous loop completes. The caller must discard that batch.
When several workers throw, only the first exception captured is reported.
Aborts, termination in nonthrowing functions and runtime shutdown during a
submission cannot be recovered this way.

## Python

```python
import numpy as np
import spectre.RayTracer as rt

rt.initialize(num_threads=1)  # Once per process, before other Kokkos calls
camera = rt.Camera(
    position=[0., 0., 0.], focus=[1., 0., 0.], up=[0., 0., 1.],
    projection=rt.PerspectiveProjection(opening_angle=[60., 40.]),
    resolution=[8, 6], center_rays=True, start_time=0., interval=0.,
    num_frames=1, integration_time=100., velocity=[0., 0., 0.],
)
scene = rt.TraceSession(rt.Minkowski(), camera, target_radius=20.)
parents = np.array([17], dtype=np.uintp)
offsets = np.array([[0.25, -0.5]], dtype=np.float64)
ids = np.array([1001], dtype=np.uintp)
rays = scene.trace_rays(parents, offsets, ids)
beams = scene.trace_beams(parents, offsets, ids)
```

Pass C-contiguous arrays with shapes (n,), (n, 2) and (n,). Python defaults
the beam length scale to the target radius. The bindings copy inputs to
native samples before releasing the GIL for integration. Returned dictionaries
own their NumPy arrays. Obtain the scene metadata separately from
`scene.metadata`. The existing module-level functions retain their signatures
and return formats.

## Samples and reuse

* An input row names a global parent pixel and an explicit sample ID.
  The pair must be unique within each call. An invalid parent, nonfinite
  offset, absent ID or duplicate pair rejects the entire batch before
  integration. Empty input produces empty output. Repeated physical launches
  with distinct IDs are allowed and each is traced.
* Add the offsets to the parent column and row, positive right and down,
  in camera pixels. Offsets may leave the parent pixel or image. No additional
  snapping or wrapping is applied. Supply perspective or spherical cameras.
  At a degenerate pole the kernel reports an invalid launch.
* The caller owns partitioning, scheduling and persistence. A session does
  no deduplication across calls. Join rows using the parent and ID. Before
  reusing a result check the session key for the appropriate kind, the parent
  and both exact offsets. The ID alone cannot identify a physical launch.
  Use `ray_key()` or `beam_key()` in C++ and the corresponding properties in
  Python. The keys exclude scheduling and the ordinary key excludes stencil
  parameters. The beam key identifies the numerical derivative method.
  Keys include Kerr boost components in addition to legacy metadata. Reuse
  requires `beam_cache_reusable(scene.metadata())` or a true `CacheReusable`
  metadata entry in Python. Only analytic backgrounds have been qualified.
* Each RayBatch owns its input rows and aligned ReferenceRay vector.
  Each BeamTable owns reference-counted host views. Copies of one BeamTable
  share views. Separate calls always return independent storage. Retained
  scratch grows with the largest working batches. `capacities()` reports
  ordinary and tangent launch-state capacities.

## Reading the results

For ordinary sky require an escaped status, a target crossing and no
ambiguous, grazing or degenerate flag. Escape at an independent cutoff can
lack a crossing. Only capture implies zero sky contribution. A failed,
time-limited or outside-background ray has no trusted sky answer.

A tangent row can contain a central crossing with unavailable derivatives.
If side probes fail after the configured retries, the central ray can be
integrated again independently. Check `beam_status` or `BeamReason` before
using derivatives. A finite crossing time alone is insufficient. Valid
rows supply the launch axes, pixel Jacobian A, event-corrected sky Jacobian S
and signed angular determinant. The pixel derivative is S times A. Assess
conditioning before interpreting orientation or inverting the map. Ordinary
rows contain no derivative.
