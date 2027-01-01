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

## Explicit compact Kerr beams

For a stationary unboosted Kerr solution or the supported Minkowski
limit, select compact rates through `TraceOptions::solver`. Ordinary rays
use the double kernel. For beams, `KerrBeamMethod::DirectionalAD` (the
compact default) requires SPECTRE_AUTODIFF. Select
`KerrBeamMethod::Internal` to propagate both directional derivatives in
one pass in either build. This choice requires `RayBackend::CompactKerr`.
A compact TraceSession validates beam support on construction because
it provides both ordinary and coupled calls. The Python attribute
`compact_beams_available` describes the default DirectionalAD method.

Use `ray_tracing::kerr_beam_method_available(method)` from
`ParallelAlgorithms/RayTracer/KerrSolver.hpp` or the same function in
`spectre.RayTracer` to check a specific method. This checks the build
only. It cannot authorize an incompatible background such as a boosted
hole or a numerical provider. A moving observer is allowed.

| Path | AD off | AD on |
|---|---|---|
| Legacy ordinary or stencil (overall default) | Yes | Yes |
| Compact ordinary with either beam setting | Yes | Yes |
| Compact beam or session, method omitted | No | Yes |
| Compact beam or session, DirectionalAD | No | Yes |
| Compact beam or session, Internal | Yes | Yes |

An unavailable beam request raises before integration. There is no
automatic substitution. Internal is specific to CompactKerr. For example,
run each supported explicit method with the same inputs as follows.

~~~python
import spectre.RayTracer as rt

background = rt.KerrSchild(1., [0., 0., .5])
camera = rt.Camera(
    [30., 0., 0.], [0., 0., 0.], [0., 0., 1.],
    rt.PerspectiveProjection([60., 46.8]), [4, 3], True, 0., 0., 1, 200.,
)
for method in (rt.KerrBeamMethod.Internal, rt.KerrBeamMethod.DirectionalAD):
    if rt.kerr_beam_method_available(method):
        solver = rt.SolverOptions(
            rt.RayBackend.CompactKerr,
            rt.PhysicalErrorControl(angular_tolerances=[1.e-8, 1.e-8]),
            beam_method=method,
        )
        arrays, metadata = rt.trace_beams(
            background, camera, target_radius=60., abs_tol=1.e-12,
            rel_tol=1.e-12, solver=solver,
        )
        print(metadata["DerivativeMethod"], arrays["BeamValid"].sum())
~~~

The optional physical controller uses the mass as its default position
scale. Supply a positive `length` for flat space. It combines the two
angular entries of each row with a Euclidean norm, including log energy.
Omitting the angular pair uses the central absolute and relative
tolerances. Omit the entire physical controller for componentwise error
control. Reuse the same options when executing a beam request. The
internal method records `DerivativeMethod=InternalF1` and changes the
beam key. An ordinary ray key is independent of the beam method.
A bare frame file does not store a complete cache identity. Retain the
live session ray key and sample identities separately for ordinary reuse.
A failed variation during integration restarts the central ray from
launch with the same ordinary solver. A recovered crossing has status
`Unavailable` and no usable columns or determinant.

## Step acceptance and coordinate time

The host integrator uses the Dormand–Prince 5(4) embedded difference
with dense output. Write y for the packed state, f for its initial rate,
h for the signed trial step and e for the embedded difference. By default,
for each of the seven ray or 21 beam entries it computes

```
d[i] = abs_tol + rel_tol * (abs(y[i]) + abs(h) * abs(f[i]))
r[i] = abs(e[i]) / d[i]
E = max(r)
```

Beam position variations already include division by the length scale.
The same tolerances apply to every component. Each denominator must be
finite and positive. Each ratio must be finite before reduction. A finite
E above one requests a smaller step. One is accepted. The controller
can increase the step only below one half. This tests local truncation
error. It gives no global bound on crossing coordinates or parity near
a critical curve.

The endpoint must be finite and distinct from the start for a nonzero
duration. A zero duration takes no steps. The solver clips a proposal
that would pass the endpoint and checks signed progress at every trial,
including internal retries. Each accepted interval must advance to a
finite time before history interpolation or event processing. A final
step of one representable spacing is allowed. Dense interpolation at
large epochs still has the resolution of the time coordinates.

Invalid normalization or loss of progress fails the affected ray. Frame
results and histories for that row are NaN. Reference and session rays
have no usable crossing. A failed augmented solve has missing beam data
even when the invalid component belongs only to a tangent. Ordinary
restart handles unavailable stencil sides or unavailable analytic
variations with a valid center. After successful
steps the order remains capture, target crossing, escape cutoff and
time limit. Only the supported host solver uses this checked controller.
Study generation retains its private controller and the outer time checks.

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
check beam_cache_reusable (Python cache_reusable), the matching ray or
beam key and both exact offsets.
A session retains capacity and performs no cross-call deduplication.
Do not overlap numerical background reloads and queries.

### Camera launches and energy

The C++ Camera constructor, the Velocity option and Python Camera velocity
argument take coordinate velocity \f$v^i=dx^i/dt\f$. The orbit and ZAMO
helpers also return coordinate velocities. With spatial line element built
from \f$dx^i+\beta^i dt\f$, the Eulerian three-velocity is
\f$(v^i+\beta^i)/\alpha\f$. A normal observer has
\f$v^i=-\beta^i\f$. Check timelikeness in the local metric. A prescribed
velocity affects aberration and energy while the position stays fixed
between frames.

The focus must differ from the position. After projecting the up guess
into the observer's rest space, its squared length perpendicular to the
view must exceed 64 times double precision machine epsilon times its
rest-space squared length. This leaves a roundoff margin when subtracting
nearly parallel vectors and allows arbitrary roll and nonorthogonal input.

Perspective angles are finite and strictly between 0 and 180 degrees.
Spherical projection permits the full 360 by 180 degrees. Orthographic
extents are positive finite lengths. Each displaced orthographic ray
requires local fields at the frame epoch. Carry the coordinate components
of the observer and forward leg to that point, normalize the observer,
then project and normalize the leg in its rest space. This convention
does not perform parallel transport. Regenerate old orthographic frame
tables before comparing or combining results.

The future photon has unit camera-frame energy. Backward integration
starts at zero in the Redshift column, which stores
\f$L=\ln(E/E_c)\f$ for Eulerian energy \f$E=\alpha k^0\f$ and its
ray-specific launch value \f$E_c\f$. Capture uses the strict test
\f$L>\mathtt{max\_redshift}\f$. This is a stopping heuristic. A captured
status alone cannot locate a horizon. Inferring a physical source
redshift also requires the emitter's motion. Bare frame rows omit
the launch energy and the full configuration needed to identify a run.

### Tracing one photon to a source in C++

Use `trace_photon` with an already initialized background and a positive
backward duration. The caller keeps the background valid during the call.
Supply inertial position, normalized covariant spatial momentum and L.
The photon below moves toward negative x in forward time. Tracing into
its past from epoch 1 reaches x = 2 at epoch -1.

~~~cpp
#include <cmath>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/PhotonEvents.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

int main() {
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  flat.initialize({-3., 1.});
  PhotonOptions options{2.};
  options.energy_limit.reset();
  options.emission = std::array{-2., 0.};
  const PhotonState launch{0., 0., 0., -1., 0., 0., 0.};
  const auto result = trace_photon(flat, launch, 1., 4., options);
  return result.visibility == SourceVisibility::Reached and result.event and
                 std::abs(result.event->epoch + 1.) < 1.e-12
             ? 0
             : 1;
}
~~~

`PhotonOptions` takes a positive coordinate radius. The source emits
continuously unless given a closed interval of absolute coordinate times.
The sphere is transparent outside that interval. An outward crossing in
tracing order counts even at launch or exactly at an emission or duration
endpoint. A proven simultaneous source wins over an independent escape
radius or energy limit. Inspect all the event flags. Escape is an outward
crossing, or immediate at launch outside the escape radius. Energy stops
at the onset of strict exceedance, immediately if already above. Equality
alone does not suffice. The default limit is 5. Reset it to disable it.

`Reached` requires an admissible crossing. `Excluded` means the relevant
emission interval was empty or completely searched to numerical accuracy.
For continuous emission a finite search without a hit leaves `Unknown`.
Check `stop` and `evidence` before consuming an optional event. Limits,
missing data, failures and unresolved order leave visibility unknown.
An event at an energy limit has no associated sky derivative.

`searched` runs from the launch epoch to the event or last safe progress.
`elapsed` is positive toward the past. Inspect `safe` separately from
`event` and the failed query's `diagnostic_epoch`. A later driver could
restart from a fully searched state with the same launch energy convention.
Preserve remaining work limits and the source interval across restarts.
There is no history, automatic retry or restart in this API.

Set `abs_tol` and `rel_tol` for trajectory accuracy. The dense root time
uncertainty estimates interpolation roundoff only. Refine the trajectory
independently near a visibility boundary. Separate budgets bound trials,
field queries and root work. Root work counts step checks, isolation nodes
and bisections. No frame, reference ray, beam, session or file reader
selects this API implicitly. Legacy Captured remains a heuristic.

### Chronological rays, fans and tangent beams

Choose this policy explicitly. Legacy tracing, calibration and display
keep their old contracts. The raw visibility code alone is insufficient.
Use `assess_source(result)` in C++ or `assessment(evidence)` in Python.
A Crossing is a numerical arrival with finite accuracy. Only ModelAbsent
establishes absence under the emission model. A NumericalMiss means the
computed ray exhausted support. Accumulated trajectory error can change
that answer. Treat both NumericalMiss and Incomplete as unresolved when
asking for physical classification. A cap says nothing about darkness.

This C++ program prints stop, elapsed time and derivative availability.
It first encounters a launch limit and then reaches the source.

~~~cpp
#include <iostream>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

int main() {
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  flat.initialize({-4., 0.});
  Camera camera{{{0., 0., 0.}}, {{1., 0., 0.}}, {{0., 0., 1.}},
                PerspectiveProjection{{60., 60.}}, {3, 3}, true,
                0., 0., 1, 4.};
  camera.initialize(0, flat);
  TraceOptions controls{};
  controls.max_redshift = -1.;  // Artificial launch limit for this example
  EventPolicy policy{EventMethod::Tangent};
  for (bool enabled : {true, false}) {
    policy.limit_energy = enabled;
    auto row = trace_event_sample(flat, camera, {1., 1.}, controls,
                                  LightBeamOptions{2., 2.}, policy);
    const auto& r = row.members.front().result;
    std::cout << static_cast<int>(r.stop) << " " << r.elapsed << " "
              << row.jacobian.has_value() << "\n";
  }
}
~~~

For batches initialize Kokkos and construct a TraceSession as for legacy
beams. A resolved CameraSequence camera needs the original global frame
index. Set `EventRequest::policy`, a batch number and the complete ordered
`samples` with explicit IDs. Set `request.key` once with
`beam_cache_key(session.event_metadata(request.policy))`. Pass the request
to `session.trace_events(request, rank, ranks)`. Returned rows start at
`first` in the request. Each rank receives the quotient in request order,
plus one on the first remainder ranks. The session checks the live key
even for empty ranks. Only identified analytic scenes are reusable.
Use new requests for this independent sampling path. Existing calibrated
refinement plans cannot select it.

The policy inherits session duration, target, tolerances, solver, stencil,
escape radius and energy threshold. Set limit_energy false to disable the
threshold. Emission is an optional closed pair of absolute coordinate
epochs. Trial, query and root limits default to 100000, 1000000 and
10000000 per independent member. An interrupted trial can leave trials
above accepted plus rejected. Queries count provider calls and compact
rate evaluations including launch validation and derivative readout.
Probes are included in queries. A missing side can trigger one ordinary
restart using only remaining work. Root units count step checks, isolation
nodes and bisections. There is no shared rank budget.

Python supplies HDF5 persistence for the same C++ results. This example
prints stop, elapsed time and derivative reason. For separate jobs use
`write_request(path, req)` once and `read_request(path, s, p)` on each
rank. Submit the unchanged plan with rank and ranks to execute. Write a
fresh path per rank, including empty parts.

~~~py
from tempfile import TemporaryDirectory
from pathlib import Path

import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev

rt.initialize(num_threads=1)
cam = rt.Camera(position=[0., 0., 0.], focus=[1., 0., 0.], up=[0., 0., 1.],
                projection=rt.PerspectiveProjection([60., 60.]),
                resolution=[3, 3], center_rays=True, start_time=0.,
                interval=0., num_frames=1, integration_time=4.)
s = rt.TraceSession(rt.Minkowski(), cam, 2., max_redshift=-1.)
p = rt.EventPolicy()
p.method = rt.EventMethod.Tangent
with TemporaryDirectory() as tmp:
    for enabled in (True, False):
        p.limit_energy = enabled
        req = ev.plan(s, p, [[4, 7, 0., 0.]])
        path = Path(tmp) / f"rank-{enabled}.h5"
        ev.write_events(path, ev.execute(s, p, req))
        d = ev.read_events([path], req.key).arrays
        print(d["Stop"][0, 0], d["Elapsed"][0, 0], d["Reason"][0])
~~~

#### PhotonEvents schema 1

The standalone ReadEvents module also works alongside ReadBeams on the
Python search path with only h5py and NumPy. PhotonRequest stores Version,
Key, Batch, Digest and the ordered Manifest. PhotonEvents adds Rank, Ranks,
Scene attributes and Rows. Each manifest row is parent, sample ID, right
and down offsets in pixels. Indices and counters are exact integers below
2^53. The key uses the sorted scene entries, 17 significant digits and
the policy version. Presence of MaxRedshift enables the cutoff. EmitFirst
and EmitLast occur together. The digest covers the key, partition, batch,
manifest and named arrays for accidental corruption detection. Use
`read_events(paths, expected_key)` for complete batches. Pass requests in
batch order as the third argument to check every manifest. Rows concatenate
by batch then request order. Inspect batches for the original counts.
Use `lookup(samples, key)` for exact ID and offset joins. Use `work()`
for sample and batch totals. Legacy beam files use a separate group.

All row datasets are binary64. The leading dimension is local sample.
An absent floating field is all NaN. Row fields are Direction (3), Axes
(2 by 3) in right, forward, up components, PixelJacobian (2 by 2),
Reason, Jacobian (2 by 3), SphereColumns (2 by 7) and TimeColumns (2).
The angular axis comes first. Only Reason 0 supplies Jacobian. The last
two fields require a valid tangent solve. At a regular source the fixed
time variation Z with position X becomes Z plus the coordinate-time RHS
times dt, with dt = -(x dot X)/(x dot dx/dt). Differentiate the normalized
negative momentum after that projection. The angular determinant is the
sky direction dotted into the cross product of Jacobian rows. Multiply by
the determinant of PixelJacobian for pixel parity. No derivative certifies
a whole pixel.

Other fields have a second dimension of one for Ray and Tangent or five
for Fan in center, +1, -1, +2, -2 order. Fan offsets normalize direction
plus or minus spacing times a rest axis. Each launch has its own solve.
Reject a second difference above 0.1 times the first difference plus
1e-14. Member fields are as follows.

- Launch, Event and Safe have seven components in photon order. Energy
  is the Eulerian launch energy in camera frequency units. Sky (3) is
  normalized negative covariant momentum at a source. Check its finiteness
  and quality separately from the presence of Event.
- Searched (2), EventEpoch, SafeEpoch and DiagnosticEpoch use absolute
  coordinate time. Elapsed and Uncertainty are intervals. Dense uncertainty
  excludes global trajectory error. A diagnostic can come from readout.
- Outward, Grazing, Ambiguous, AtSource, AtEnergy, AtEscape, AtSupportEnd,
  AtTimeLimit and Boundary are binary. Boundary withholds derivatives at
  launch, coincident limits and active emission or duration edges.
- Attempts, Trials, Accepted, Rejected, Queries, Probes and RootWork count
  work. Attempts zero means unlaunched, overriding the failed placeholder.
- Stop codes 0 through 11 are Source, EnergyLimit, EscapeRadius, TimeLimit,
  SupportEnd, TrialLimit, QueryLimit, RootLimit, Unavailable, InvalidData,
  Failed and Ambiguous. Only the first five can have events. EmptySupport
  has no event. Safe is absent before launch validation.
- Visibility codes 0 through 2 are Reached, Excluded and Unknown. Evidence
  codes 0 through 3 are Crossing, EmptySupport, SearchedSupport and
  Incomplete. Assessment codes in that order are Crossing, ModelAbsent,
  NumericalMiss and Incomplete.
- Row Reason codes 0 through 11 are Valid, NotRequested, Pole, Missing,
  Grazing, Boundary, SideFailure, ReadoutFailure, IllConditioned, Mixed,
  NotSmooth and Ambiguous. Check each member even when Reason is nonzero.

### Source-aware diffuse patches

Use `SourcePatch` for small **uncalibrated** centered perspective patches
with square pixels. Supplied frames and resolved sequence frames are
supported. Pass the global frame to the session for a resolved sequence.
This interface gives no eligibility for calibrated screen reconstruction.
The default directly integrates C8 points. It never retries.

~~~python
import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev
from spectre.RayTracer import SourcePatch as sp

rt.initialize(num_threads=1)
camera = rt.Camera(
    [0., 0., 0.], [1., 0., 0.], [0., 0., 1.],
    rt.PerspectiveProjection([60., 60.]), [1, 1],
    True, 3., 0., 1, 4.,
)
session = rt.TraceSession(rt.Minkowski(), camera, 1.)
policy = rt.EventPolicy()
patch = sp.plan(session, policy, [(0, 0)])
table = ev.execute(session, policy, patch.request)
pixel = sp.render(patch, table)[0, 0]
assert pixel["known"][0] == pixel["flux"][0] == pixel["omega"]
~~~

Pass a parallel Boolean `mask` to plan. Only active pixels are returned.
The radius-two disk includes halo cells outside the target set. Each
cell contributes up to eight shared C8 samples, weighted by exp(−r²)
in pixel coordinates. Use `ev.write_events` and `ev.read_events` with
the original key and request list to replay complete ranks. The patch
retains its mask and ordered targets. Reuse it for replay.

For a Tangent or Fan policy, `reconstruct=True` selects one fixed
cell-center owner per cell. Supply `fallback` as an explicit list of
C8 keys for direct evaluations instead, under the same policy. The
displaced estimate normalizes the central sky plus the pixel offset
times PixelJacobian transposed times Jacobian. It requires a valid
derivative and a regular center. Every estimate carries geometric
uncertainty. An absent or missed owner leaves displaced nodes incomplete.
A flagged direct crossing can provide light at that exact node.

Each pixel contains `frame`, `epoch`, `key`, and parallel lists.
Each `records` item gives the target and owner (parent, ID, right,
down), route and raw event arrays. Treat shared owner records as
read-only. Each `masks` item gives normalized weight, target assessment,
usable crossing, geometric uncertainty and missing photometry.
The four `assessment` fractions follow ReadEvents order. Independently,
`partition` gives usable, established zero and unresolved fractions.
Only direct EmptySupport establishes zero. A searched exclusion is a
numerical miss. Use the raw owner flags to distinguish stop causes.

The eight linear diffuse_skies channels have unit upper bounds. No
redshift or other intensity transfer is applied. Divide weighted light
by **all** kernel weight and multiply by C8 pixel solid angle to obtain
`known`. Add solid angle times unresolved fraction to obtain `upper`.
These are conditional discrete bounds assuming accepted contributions
are correct. They exclude integration, reconstruction and quadrature
error and do not apply to stars. Incomplete `flux` is NaN unless the
caller explicitly requests `preview_zero=True`, which returns the known
part for display. Inspect both masks and bounds even in preview mode.

The C++ kernel accepts validated owner evidence. Supply right and down
derivative vectors only for a valid differential. Direct nodes use
zero displacement.

~~~cpp
#include "ParallelAlgorithms/RayTracer/SourceFilter.hpp"

auto white_example() {
  using namespace ray_tracing;
  const screen::SourceNode node{1., SourceEvidence::Crossing,
                                PhotonStop::Source, false, {},
                                {{1., 0., 0.}}, {}};
  return screen::filter_sources(.5, std::array{node}).flux[0]; // 0.5
}
~~~

### A supplied observer at one event

Use an ObserverState to pass a single event from an external calculation.
It owns its numbers in the same inertial coordinates as the metric.
Position is a three-vector (x,y,z). The four separate contravariant
legs each have components (t,x,y,z). In Python supply one-dimensional
sequences of lengths 3 and 4 respectively. Both construction steps copy
the inputs. The state has no pixel, background or lifetime dependency.

In a flat chart an observer looking along +x with +z up has −y to the
right. Given a Minkowski background called `flat`, the C++ interface is

~~~cpp
using namespace ray_tracing;
const ObserverState event{2., {0., 0., 0.}, {1., 0., 0., 0.},
                          {0., 1., 0., 0.}, {0., 0., 0., 1.},
                          {0., 0., -1., 0.}};
auto camera = Camera::from_observer(
    event, PerspectiveProjection{{60., 40.}}, {3, 3}, true, 30.);
camera.initialize(0, flat);
const auto resolved = camera.observer_state();
~~~

The equivalent Python example traces nine ordinary rays.

~~~python
import spectre.RayTracer as rt

event = rt.ObserverState(
    epoch=2., position=[0., 0., 0.], four_velocity=[1., 0., 0., 0.],
    forward=[0., 1., 0., 0.], up=[0., 0., 0., 1.], right=[0., 0., -1., 0.]
)
camera = rt.Camera.from_observer(
    event, rt.PerspectiveProjection([60., 40.]), [3, 3], True, 30.
)
rows, status = rt.trace_frame(rt.Minkowski(), camera)
resolved = camera.observer_state
~~~

Use the same accessor on an initialized look-at camera. A TraceSession
initializes its own copy. To export from the original Python camera use
trace_frame or beam_metadata on that camera first. The velocity getter
returns spatial four-velocity components divided by the time component.
The direction getter denotes the forward leg. No focus or up guess is
recovered. The old look-at constructor and options still apply.

The factory checks finite input and positive time component. At frame
initialization Camera checks the local metric and the full Gram matrix
in (four_velocity, forward, up, right) order against (−1,1,1,1) on the
diagonal and zero elsewhere. For each entry the absolute tolerance is
128 times double precision epsilon times the greater of one and the sum
of absolute contraction terms. An allowance above 1e−9 fails validation.
The spatial permutation to (right, forward, up) is cyclic and preserves
handedness. In the observer rest space forward cross up equals right.
The camera keeps the supplied legs unchanged. For unit viewing components
in launch order, subtract the corresponding spatial leg combination
from the four-velocity to get the future photon.

After integration_time, optional factory arguments are only_upper_half,
start_time, interval and num_frames. Defaults select the full screen,
the event epoch, zero interval and one frame. A single requested index
must be in range and start_time + frame × interval must equal the epoch
exactly in double precision. A larger schedule permits addressing one
event by index. Bulk trace_frames rejects a supplied multi-frame camera.
After PUP unpack, initialize the supplied camera again before use.
The Camera PUP layout has changed. Use matching binaries for migration.

Ordinary orthographic frames use the local screen rule above. Orthographic
beams and reference rays, and calibrated screen and diffuse operations
on supplied frames, are unsupported. General point-camera sessions
include all resolved legs in their existing geometry keys.

### Prescribed camera sequences

A CameraSequence owns a nonempty list of ObserverState values in strictly
increasing inertial coordinate time. Supply explicit epochs. They may be
nonuniform. No interpolation, velocity inference or transport is performed.
The camera may jump between events. Use one projection, resolution,
center sampling flag, positive integration duration and optional
only_upper_half setting for the whole sequence.

With an initialized tracing runtime and a Minkowski background named
`flat`, the C++ API in
`ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp` is

~~~cpp
using namespace ray_tracing;
const ObserverState first{1., {0.,0.,0.}, {1.,0.,0.,0.},
                          {0.,1.,0.,0.}, {0.,0.,0.,1.}, {0.,0.,-1.,0.}};
auto second = first;
second.epoch = 1.25;
second.position[0] = 2.;
const CameraSequence sequence{{first, second},
                              PerspectiveProjection{{60., 40.}},
                              {3, 1}, true, 30.};
const auto rows = trace_sequence(make_not_null(&flat), sequence);
auto camera = sequence.resolve(1);
flat.initialize(camera.time_bounds(1));
camera.initialize(1, flat);
~~~

In Python, this example traces the second frame twice and keeps its
global index. The session is independent of the batch.

~~~python
import spectre.RayTracer as rt

flat = rt.Minkowski()
legs = ([1,0,0,0], [0,1,0,0], [0,0,0,1], [0,0,-1,0])
events = [rt.ObserverState(1., [0,0,0], *legs),
          rt.ObserverState(1.25, [2,0,0], *legs)]
sequence = rt.CameraSequence(events, rt.PerspectiveProjection([60,40]),
                             [3,1], True, 30.)
rows = rt.trace_sequence(flat, sequence, frames=[1,0,1], num_output_steps=3)
session = rt.TraceSession(flat, sequence.resolve(1), 20., frame=1)
~~~

Indices start at zero in the original sequence. Use state(i) to copy the
prescription and resolve(i) to make an independent supplied camera.
Pass frame=i to trace_frame, TraceSession, beam or reference APIs with
that camera, even when processing a subset. Its start_time is the selected
epoch, interval is zero and num_frames retains the sequence size. It
accepts only its bound index. Use trace_sequence for multiple events.
The metric and tetrad are checked at each event using background bounds
[epoch − integration_time, epoch]. After migration, initialize again
before use. The Camera binary layout includes an optional bound index.

Omitting frames selects all events. Results follow request order.
Python dictionaries contain Frame, Epoch, FirstRay, State (N,7),
RayStatus (N) and, when requested, History (N,steps,7). N is local to
the rank. Global ray indices start at FirstRay. Results remain in memory
for the selected batch. Use smaller subsets to bound memory.

For optional output, give each writer an exclusive new .h5 destination
and select distinct frame indices. All indices are checked before tracing.
A later invalid central metric or tetrad raises an exception. Already
written frames remain in the file and the failing frame is absent.
Retry the needed indices with a fresh filename. There is no transaction
for filesystem errors and no partial list is returned after an exception.
Keep the prescription and tracing settings alongside ordinary output.
A frame number alone cannot identify its pose.

### Freely falling observers

Use `integrate_timelike` to sample a unit-mass geodesic in inertial coordinates
(G = c = 1). It loads one background interval covering the initial time and
all requested epochs. Supply a nonempty, strictly increasing list of finite
coordinate times. A backward branch still has a future four-velocity. The
solver integrates elapsed proper time from zero on each branch and adds the
initial proper time at output. No camera or parallel runtime is needed.

~~~cpp
#include <stdexcept>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/Timelike.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

inline void sample_observer() {
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const TimelikeInitial start{1., {2., 1., -1.}, {1.25, .75, 0., 0.}, 3.};
  const auto path = integrate_timelike(make_not_null(&flat), start,
                                       {-1., 1., 4.});
  if (path.status != TimelikeStatus::Success) {
    throw std::runtime_error(path.message);
  }
  // path.samples.back().proper_time is 5.4 in these units.
}
~~~

~~~python
import spectre.RayTracer as rt

flat = rt.Minkowski()
path = rt.integrate_timelike(
    flat, 1., [2., 1., -1.], [1.25, .75, 0., 0.], [-1., 1., 4.],
    proper_time=3., abs_tol=1.e-11, rel_tol=1.e-11,
    initial_step=.1, max_step=1., max_trials=100000,
)
if path.status != rt.TimelikeStatus.Success:
    raise RuntimeError(path.diagnostic_epoch, path.message)
assert abs(path.samples[-1].proper_time - 5.4) < 1.e-12
# Prescribed constant boosted axes for this flat example only.
events = [
    rt.ObserverState(s.epoch, s.position, s.four_velocity,
                     [.75, 1.25, 0., 0.], [0., 0., 0., 1.], [0., 0., -1., 0.])
    for s in path.samples
]
seq = rt.CameraSequence(events, rt.PerspectiveProjection([60., 40.]),
                        [3, 1], True, 30.)
~~~

The example shows the default controls. Each trial uses the maximum component
error scaled by absolute tolerance plus relative tolerance times the larger
endpoint magnitude. The trial limit spans both directions. Accepted steps
supply dense output. Malformed requests raise an exception. Reported runtime
failures return empty samples, a status, message and diagnostic coordinate
time. The result owns all samples. Each holds xyz position, txyz contravariant
four-velocity, proper time, covariant spatial momentum divided by W, Eulerian
Lorentz factor W, log(W/W0), constraint and normalization residuals and eight
coordinate rates in position, momentum, log energy and proper time order.

Check the residuals before reuse. Success does not guarantee the much tighter
local tetrad checks. Refine the orbit if necessary and supply independent
spatial axes. Velocity alone does not determine orientation. Choose times
within the regular domain of the background. A regular horizon imposes no
special stopping condition. There is no physical singularity detector.

### Gyroscopic attitude along a geodesic

Use `transport_observer` with one future, oriented tetrad in inertial
coordinates. The initial state must already satisfy the local Camera checks.
The solver advances all three legs and the orbit at the same stages, without
requiring a projection. Use increasing coordinate epochs on either or both
sides of the initial event. On the past branch the velocity remains future
directed. The integration controls and clock have the same meanings as for
`integrate_timelike`. The component error test also covers the transported
variables, so steps may differ.

~~~cpp
#include <stdexcept>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"
#include "ParallelAlgorithms/RayTracer/Transport.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

inline ray_tracing::CameraSequence falling_camera() {
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const ObserverState initial{1., {2., 1., -1.}, {1.25, .75, 0., 0.},
                              {.75, 1.25, 0., 0.}, {0., 0., 0., 1.},
                              {0., 0., -1., 0.}};
  const auto path = transport_observer(make_not_null(&flat), initial,
                                       {-1., 1., 4.}, 3., {}, true);
  if (path.orbit.status != TimelikeStatus::Success) {
    throw std::runtime_error(path.orbit.message);
  }
  return CameraSequence{path.observers(), PerspectiveProjection{{60., 40.}},
                        {3, 1}, true, 30.};
}
~~~

~~~python
import spectre.RayTracer as rt

flat = rt.Minkowski()
initial = rt.ObserverState(
    1., [2., 1., -1.], [1.25, .75, 0., 0.], [.75, 1.25, 0., 0.],
    [0., 0., 0., 1.], [0., 0., -1., 0.],
)
path = rt.transport_observer(
    flat, initial, [-1., 1., 4.], proper_time=3., restore=True
)
if path.orbit.status != rt.TimelikeStatus.Success:
    raise RuntimeError(path.orbit.diagnostic_epoch, path.orbit.message)
seq = rt.CameraSequence(path.observers(), rt.PerspectiveProjection([60., 40.]),
                        [3, 1], True, 30.)
rows = rt.trace_sequence(flat, seq, frames=[2, 0])
assert [r["Epoch"] for r in rows] == [4., -1.]
~~~

The result owns raw kinematics in `orbit.samples` and matching tetrads in
`frames[i].raw`. The default `restore=False` requires the raw tetrad to pass.
With `restore=True`, output conversion normalizes the velocity, projects each
axis into its rest space and symmetrically orthonormalizes the triad. This
operation is limited to raw Gram errors at most 1e-8 and absolute component
changes at most 1e-7. The final event must still pass the strict checks.
Never use restoration as evidence of orientation or orbital accuracy.
Compare with a refined solve.

Inspect `raw_valid`, `gram_ratio`, `velocity_change` and `axis_change`.
The optional `event` contains the accepted output. Its W is the raw W
multiplied by `energy_scale`, and its L gains log of that scale. Coordinate
velocity and normalized momentum are unchanged. Proper time remains the
integrated value. No correction feeds back into the solver.
`observers()` throws on an incomplete orbit or any missing event. Keep the
original epochs and refine if needed. A resolved sequence camera still
requires initialization in its tracing background.

### Storage limits and reuse

Camera dimensions are positive. The effective height of an upper-half
frame is the ceiling of half its height. The product must fit size_t.
Rank r of P starts at floor(N r / P) and ends just before the next
boundary. A host view also needs representable signed byte counts and
strides, including all seven doubles per history sample. Available memory
can impose a smaller limit. Kokkos thread counts must fit a positive int.

Beam and request indices and counts stored as doubles must be integers
in [0, 2^53). This includes rank and batch attributes. Native sample IDs
can be wider until serialization. Offsets are finite distances in pixels.
Inspect damaged files read-only with h5py and regenerate them from the
original sample list. Rounding can erase the distinction between keys.

A full horizontal revolution means exactly 360 degrees in spherical
projection. Vertical edges stay open. Recompute partial panorama plans
and masks made before ExactLongitude/v1. The traced rays remain valid.

Legacy Minkowski data with consistent keys remain reusable. Kerr tables
require all three background boost fields in addition to mass, spin and
center. Observer velocity is independent. A missing boost is unknown.
Replay a complete legacy frame on its own or regenerate it before adding
new batches. A path or caller label cannot verify numerical content.
Opaque data permit replay only. Sky and exposure changes can reuse
trusted geometry. Always verify the live configuration before extending
a frame and use fresh output paths for regenerated data.

Each ordinary solve owns one initially empty block search order. An
augmented solve owns a center order and separate positive and negative
orders for each angular column. The const Odeint callback borrows writable
orders for that solve, including rejected steps. A zero spatial and
momentum variation skips both probes. A missing positive probe skips
the negative one at that scale. Halving the stencil preserves the orders.
If a side remains unavailable, the ordinary center starts from the
original launch with an empty order. Return and stack unwinding release
all orders. Session buffer capacity and worker reuse do not retain them.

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

### Uncalibrated full-sphere diffuse filter

For a supplied observer, use a centered spherical camera with angular extent
360 by 180 degrees, even width at least four and height at least two. This
opt-in path is separate from calibrated patches. Validate the layout before
tracing. This example traces one frame for the specified session and grid.

```python
import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev
from spectre.RayTracer import SphericalFilter as sf

policy = rt.EventPolicy()
policy.method = rt.EventMethod.Tangent
policy.restart_center = False
meta, key = rt.event_metadata(session, policy)
sf.layout(meta)
samples = [(p, p, 0.0, 0.0) for p in range(width * height)]
request = ev.plan(session, policy, samples)
table = ev.execute(session, policy, request)
grid, nodes = sf.reconstruct(table, (sf.VERSION, key))
light = sf.render(grid, nodes, 0, width * height)
```

For offline use, merge the ordered batches with `ev.read_events` and keep
the expected scene key and filter version with the frame. Disabling the
default center restart records a derivative-side failure as incomplete
and adds `RestartCenter=0` to the tangent request identity. This option
does not select the backend or prevent stencil evaluations.

Each row of `nodes` holds the launch direction, predicted inertial sky
direction and unreduced excursion. Keep rows in canonical C8 order, eight
per pixel. Use only the matching grid and frame. The spherical logarithm
projects into the event's angular axes in radians. The predictor normalizes
the central direction plus its first variation. Periodic and reflected
halos reuse these embedded directions. A radius-two Gaussian in output
pixels uses the spherical Jacobian at each occurrence. Exact target pixel
area converts means to flux. This footprint is anisotropic near the poles.

The final two arguments to `render` specify a contiguous output range.
For repeated tiles or custom skies, precompute node channels once and use
`grid.average(first, count, channels)` with all physical rows present.
Include an unresolved indicator and zero-fill unknown light before this
sum. In `render`, `preview_zero` is the known contribution to the mean.
The strict mean is NaN for any unresolved weight. Flux bounds assume
unit-bounded channels and correct inherited light. They cannot diagnose
wrong visibility, inaccurate directions or insufficient quadrature.

### Native serial diffuse reference

Use `ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp` in namespace
`ray_tracing::screen::diffuse` for deterministic full-frame replay. This
opt-in reference lives in RayTracerCore under its existing Kokkos build
guard. It requires no initialized Kokkos runtime. Use a single-threaded
BLAS for the small LAPACK calls. It does no session work or team launches.

Supply the exact compatible PhotonEvents cache keys to `Frame`. Use the
original metadata builder, including the full observer tetrad, epoch,
background, solver settings and target. Frame checks layout and common
metadata equality and retains both original strings, including signed
zeros. The two paths have distinct EventMethod and Evolution fields
(Tangent DOPRI5/21 with RestartCenter=0 and Ray DOPRI5/7). The identity
prefix is SphericalFilter-v1/C8-r0-v1/7562000/log followed by dimensions,
the byte length of the tangent key and the two keys. The complete cache
keys must already be valid for reuse. Keep sky, exposure, scheduling,
owner and generation separate. Never use object addresses as identity.

Use centered full-sphere cameras only. Width must be even and at least
four and height at least two. The v1 identity covers up to 2^24 cells.
Larger grids use C8-r0-v2 with at most 2^26 cells and neither dimension
above 2^21. This keeps all 32 fractional bits in binary64. For column x and row
y use center p = width * y + x and direct key q = 8p + slot (0 through 7).
SharedSampling.cpp defines the eight scrambled Sobol word pairs (seed
7562000, replicate zero). Its original SplitMix64 shift depends on linear
cell and axis. The legacy seed records stream provenance, independent of
the current resolution. For axis a in {0,1} the counter is
0x470010800c000000 + 2p + a below cell 2^24 on both versions.
At and above that cell use 0xc70010800c000000 + 2(p - 2^24) + a.
The high bit separates these counters from the historical replicate
range. No other replicate is supported. C8 positions use pixel edges
and axes right then down. `event_pixel` gives the fractional camera
index with zero at the first center. Do not use calibrated
LaunchEncoder rotations.

1. Submit a `Request` of one kind with the frame identity, destination,
   generation and unique keys. A worker with an initialized background
   and camera can use `trace_event_sample` one launch at a time with the
   matching policy. Convert its single member with `center_reply` or
   `direct_reply`. Keep field ownership and initialization outside this
   layer. Replay can construct the same records directly. Each `Batch`
   owns the original request and value rows in arbitrary reply order.
   Reconcile against the separately retained request before commit.
2. Construct `Renderer` with a complete center batch and a retained-array
   byte limit. Center rows store launch, two orthonormal launch axes,
   unit sky and two angular derivative vectors indexed by axis then
   Cartesian component. Axes cross to the launch direction. Use the
   event sky (negative normalized inertial momentum covector). A valid
   derivative requires an unflagged crossing. Missing derivatives retain
   the center class but leave displaced light unresolved, even for a
   center absence. Finite singular maps are valid.
3. For displacement on the launch sphere, `predict_spherical` projects
   the spherical logarithm on the axes, applies the columns and normalizes
   sky plus change. Keep d, the change norm before normalization. Zero
   displacement gives zero change. Ambiguous antipodes are rejected.
   The maximum outgoing residual r compares this predictor to each valid
   neighbor sky with atan2 of cross norm and dot, in radians.
4. For each target in row-major order, visit offsets −2 through 2 by row
   then column, then slot. Wrap longitude, reflect latitude including
   the fractional offset and shift half a turn on reflection. Preserve
   every preimage inside the inclusive radius-two disk. Multiply the
   Gaussian exp(−radius²) by 2π²/(8 width height) and sin(colatitude).
   Use ordered Neumaier summation for the full denominator, then direct
   binary64 division for L. Pixel area Ω in sr uses the sine product in
   SphericalFilter::area. Form fractions f by inherited assessment.
   Use m = sum of 2 f[h] f[k] for h increasing from 0 to 3 and k from
   0 to h−1 (Crossing, ModelAbsent, NumericalMiss, Incomplete). Accumulate
   W and M in target then occurrence order with fused multiply-add of L
   times Ω and L times the rounded product Ωm respectively.
5. Call `rank(renderer.scores(), policy)`. Index in the returned vector is
   zero-based rank. Both policies first take all slots of centers differing
   from any left, right, up or down assessment (including reflected polar
   edges), by descending M. Reasons do not subdivide assessments.
   AmSigma then ranks remaining valid maps by decreasing largest singular
   value from DGESDD of the two by three array, including valid zero.
   AmGeom instead takes remaining d > 0.01 or r > 0.001 by decreasing
   max(d/0.01, r/0.001) over available terms. Neither available means
   ineligible. Append remaining keys. All tiers break exact ties by
   decreasing W then increasing q. Freeze these decisions for the frame.
6. A count-only plan takes the first n keys. For archived charges indexed
   by q, use `select` with a maximum count and optional query budget.
   `allowance` floors the product of original tangent queries and a
   rational fraction in [0,1]. Stop before the first unaffordable key,
   accepting equality and free keys. Spend, next charge and remaining
   budget are retrospective. Reconciliation counts all reported work,
   including failures, checks overflow and rejects an overrun of an
   optional prior reservation. It cannot enforce a live ceiling. Future
   dispatchers must reserve or interrupt before overspending and fence
   replays of already committed generations.
7. Pass a complete direct batch for the selected set to `render` with a
   first pixel, count and optional pure sky function. Each call starts
   from frozen predictions. Completed replies replace every occurrence.
   Only direct ModelAbsent supplies established zero. NumericalMiss and
   Incomplete are unknown. Aborted and failed execution leave predictions
   unchanged. Preserve the reply statuses separately. Missing, stale,
   duplicate and incompatible rows throw. `filter_pixel` also works on a
   single ordered footprint of raw weights and optional linear colors.
   Unknown contributions keep the denominator and invalidate strict
   intensity and flux (NaN). Preview_zero retains only known light over
   the same denominator. Flux equals intensity times Ω. Default channels
   are white, directional RGB, one-degree checker and three bands.

All inputs are borrowed only for the call. Accessor references live with
the renderer. `storage_bytes` estimates positions, scores and predictions
before allocation. Budget input rows, key lists, sorting, pointer indices,
output and allocator overhead separately. Rendering a range bounds output
and footprint scratch only. This monolithic oracle is for small validation
frames. Large workers should regenerate C8 positions and predictions from
owned donors and use ordered local contributions.

### Tiled diffuse arithmetic

`DiffuseTile.hpp` provides synchronous local operations. A driver controls
admission, delivery and continuation. Use the same centered panorama,
sampling identity and source conventions as the serial reference.

1. Construct a `Partition` for the rectangle. Owner numbers are row-major
   tile IDs. A partial rectangle owns only its clipped cells. Bind an agreed
   configuration number to the full scene and layout, keeping worker
   placement separate. Persist the scene and physical keys across repartition.
2. Check `admission` against available bytes before allocating tile scratch.
   Its conservative estimate reserves 32 KiB per cell padded by four on
   every side. This covers one active destination, one transient peer job,
   three stencils (at most 200 taps per row each), centers, predictions,
   scores, key lists, receipts, one outgoing and incoming chunk, sparse
   corrections, local sorting and output rows for the serial study layout.
   Budget any additional resident states, allocator overhead, runtime,
   global merge, ledgers and buffered output separately. The estimate
   does not enforce an allocator limit.
3. Construct a `Stencil` over sorted output pixels. Each tap indexes the
   stencil's unique physical keys. Keep repeated taps. The uncached
   `SphericalFilter` regenerates positions and has an empty position vector.
   Use `Receipts` per pass and destination with sorted unique IDs. Edges,
   centers, classes and reverse use cell IDs. Samples and direct use C8
   keys. Pass matching typed storage as bytes. The receiver must keep the
   same output buffer alive across deliveries. Packet encoding assumes
   trusted peers with identical ABI. Use field serialization across processes.
4. Pack one requested chunk at a time, including an empty completion.
   Validate the route, key list and lengths with `accept`. Reject retries.
   If `ready()` is false, retain the inbox and owned buffers, release the
   compute slot and resume on delivery. Use `first_missing()` to diagnose
   a stall. Reserve a separate delivery credit so a waiting tile cannot
   block its producer.
5. Compute donor scores once with `neighbors` and `donor_score`. Include
   the largest valid excursion divided by 0.01 in each key's severity.
   Obtain predictions by `reconstruct` or sample delivery. Return each
   pixel's `mixture` to its sample owners. Enumerate targets with
   `pixels(id, 2)` and apply `transpose_row` in ascending target order.
   Reproducing a remote mixture can require another two cells of support.
   Restrict mixing to boundary keys only when using a compatible order.
6. Freeze scores and use `sort_key` with a global selection supplied by
   the driver. Replace all uses of each purchased key with `replacement`
   and call `filter` for affected rows. An aborted reply fails the pass.
   Send final rows to the sink before reusing scratch. Never retain spans
   across destruction of their owning stencil.

### Flat ScreenTiles protocol diagnostics

With Kokkos enabled, build target `ScreenTiles`. Run from a fresh
working directory, setting `B` and `S` to absolute build and source roots.

~~~sh
export OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_PROC_BIND=false
"$B/bin/charmrun" ++local +p2 "$B/bin/ScreenTiles" +setcpuaffinity \
  --input-file "$S/tests/InputFiles/RayTracing/Diagnostics/ScreenTiles.yaml"
~~~

Use `ScreenTiles --help` for the group summary. For camera inputs see
“Set up an HDF5 camera in ScreenTiles”. For legacy modes keep the 14
required settings and optional `StencilPolicy` and `DirectBudget` under the
single `ScreenTiles` group. Keep
`ResourceInfo` at the document root. The
[input](../../tests/InputFiles/RayTracing/Diagnostics/ScreenTiles.yaml)
shows the metadata and required options.

Ungrouped options at the document root are rejected. Move these leaves

~~~yaml
Width: 66
Chunk: 128
~~~

under the group along with the other twelve screen settings.

~~~yaml
ScreenTiles:
  Width: 66
  Chunk: 128
~~~

For mode 3, `Chunk` still limits communication records. The separate
request file controls the number of trajectories per action. The seed
only affects placement. Use `--check-options --input-file input.yaml`
to parse a deck without starting any actions. This checks option syntax
and types. Placement checks the combined settings at execution time.

[ScreenTiles.hpp](../../src/Executables/RayTracing/ScreenTiles.hpp) defines
the components, options and phase order. Its companion translation unit
registers the executable with Charm++. The
[ScreenTiles library](../../src/ParallelAlgorithms/RayTracer/ScreenTiles/)
contains the option and DataBox tags, the fixed integer array and control
singleton in `Components.hpp`, and the reduction and message actions in
`Actions/Exchange.hpp`.

`ScreenTileProtocol` owns the local state machines and wire format.
`ScreenResults` handles committed keyed payloads. The analytic launch
adapter is synchronous. `ScreenTileDiagnostics` supplies the synthetic
source, reference checks and sparse compatibility experiment. The
synthetic modes need no domain or trajectories. Keep migration and
checkpointing off during execution. Active stencils are transient.
Only idle states support serialization for restart.

| Input | Meaning |
|---|---|
| Width | Even number of columns, at least 4 |
| Height | Number of rows, at least 2 |
| Side | 1 to 64 pixels, also 128 for modes 5 and 6. |
| Frame | Positive frame ID or request file token for modes 3 through 6 |
| Generation | Positive initial generation number |
| Frames | Number of successive generations, 1 to 16 |
| Seed | Placement seed used when Shuffle is 1 |
| Shuffle | 0 cyclic, 1 shuffled, studies also allow 2 blocks or 3 weighted |
| Chunk | Records per exchange, 1 to 512 |
| Reverse | 0 for ascending chunk order, 1 for descending order |
| Capacity | Renderer admission budget in bytes across all PEs |
| StencilPolicy | Optional Retain (default) or Regenerate for correction |
| DirectBudget | Optional Legacy (default) or CountV1 for modes 4–6 |
| Mode | 0–2 synthetic, 3 probe, 4 analytic, 5 replay, 6 timed analytic |
| Verify | 0 for streaming, 1 to write comparison files |
| Fault | 0 for normal runs, 1 for direct failure, 2 for a missing payload |

The centered full sphere must satisfy the C8 limits. Admission
includes boundary strips and one slot per eligible PE up to tile count.
Synthetic mode 0 selects no keys, mode 1 selects keys divisible
by 97 and mode 2 selects all keys. Verification writes native double
rows to `tile_GENERATION_ID` files for screens of at most 196,608 pixels.

Local validation uses up to six PEs. The startup reduction counts all
tiles, including when some eligible PEs are idle.
Preparation acknowledges actual placement before admission. Publish
computes D and m only for rows within two cells of an edge, including
seams and poles. Keep these strips available until the next generation.
Render pulls forward centers and reverse strips, accumulates in target
order and finally pulls corrections. A tile can serve any of these
requests while its own workspace is parked or absent. Each destination
waits for one matching reply before issuing another request. Empty plans
also exchange one acknowledgment. Duplicate replies are errors.
A successful generation prints exactly one `VALID` line after the
singleton checks all tile completions, coverage and closure.

The cap is an admission estimate, excluding runtime and allocator costs.
Only the strip cache and control records persist per tile. The application
has no network timeout or automatic recovery for lost messages. Use an
external timeout and check the generation count as well as exit status.
Future analytic providers need separately admitted scratch and a terminal
service path that cannot wait on a parked consumer. Keep Kokkos lifecycle
management with the main program.

## Rendering point sources with StellarKernel

Link the offline CPU library `StellarKernel` and include
`ParallelAlgorithms/RayTracer/Stellar/Kernel.hpp`.
Call `stellar::render(settings, sites, cells, query, observe)`. The result owns
a row-major tile, with X fastest. Inputs remain immutable for the call.
The Triangulated observer receives locally admitted images, including
centres outside the tile. Only publish after inspecting the final mask and
incomplete flag. On exceptions discard all provisional records.

### Geometry and ownership

Use native edge coordinates, origin at the upper left, x right and y down.
Boxes are half open. Width, height and focal length describe the entire
perspective sensor in pixels. Site IDs identify physical samples. Supply a
globally consistent triangulation by zero-based indices into sites, including
failed sites. For C8 use the original q order, integer-centred addresses plus
0.5 and frozen Qbb Qc Qz Q12 simplices. Cell ID is global simplex rank.
Include all incident neighbors at shared edges and vertices, even across
partitions. An engaged correction replaces a prediction unconditionally.
Use an unavailable correction for a missing purchased answer. Never pass a
withheld result.

Supply coverage as a conservative rectangle of fully meshed image centres.
This is a caller assertion, independent of whether those triangles are
admissible. Missing topology inside that rectangle must be represented by
invalid sites or by reducing coverage. An empty mesh cannot certify a field.
The kernel checks duplicate keys and simplices, not planarity or global
coverage. For the default stamp, cover the tile expanded by four pixels,
plus the sites needed to close incident cells. Even sensor edges can need
exterior sources. A crop is not a sensor.

Query takes a unit centre, Euclidean chord radius and synchronous sink.
Return all sources in the closed cap, optionally a superset. Use a spatial
index or reverse query over verified batches. Normalize before indexing.
Deliver each uint64 ID once per cell in ascending order across all batches.
Return false for incomplete coverage. Use one common right-handed inertial
basis for sites and rows. Apply catalogue and field rotations upstream.
The kernel renormalizes finite nonzero vectors. It uses no longitude chart.
The normalized sum defines a cap centre. Its minimum dot with a vertex
bounds the dot with any normalized positive combination from below, since
the convex sum has norm at most one and the minimum is positive. Inflate
maximum chord by 1e-12 as in the benchmark.

### Numerical conventions

D has columns of detector edges and V has the three unit sky columns.
Reject absolute detector determinant below 1e-10 px², edges above 1.6 px,
sky edges above edge_radians (default 0.045), absolute sky determinant
below 1e-16 or below 1e-8 times the squared longest chord. The last test
adds a skinny-triangle safeguard. Evaluate triple products after subtracting
the first column from the others. Solve V z = n by determinants and require
positive sum. Set w = z / sum(z), reject weights below -1e-10. Weights at
most 1e-10 identify opposite edges. For two, use the remaining vertex.
Lowest admitted incident cell ID owns the tie. No distance clustering.
Require normalized forward chord residual at most 1e-9. These empirical
tests give no error bound at caustics or unresolved folds.

For v = Vw the derivative of normalization projects each derivative onto
the tangent plane and divides by |v|. Dotting the derivative cross product
with n removes the projected-out terms. The signed source density is
det(V)/(det(D) |v|³) sr per pixel². Its sign is the archived parity.
A launch vector proportional to (x-W/2,H/2-y,f) in right, up, forward
coordinates has unsigned density f/length³. Divide that by absolute source
density for local mu. Multiply already attenuated integrated linear XYZ by
mu once at g = 1. A later response model must receive mu separately.
No diffuse weight, exposure, extinction or display mapping enters here.

### Deposition and limits

In Triangulated each pixel receives the product of Gaussian CDF differences,
sigma = FWHM/sqrt(8 ln 2). Defaults are 1.5 px and floor(centre) ±4
inclusive, without renormalization. Retained, adjacent (on sensor outside
tile), physically clipped and tail vectors partition incident image flux
up to rounding. Optional interior/exterior rasters separate centre classes.
Sum disjoint pixel tiles only. Never sum replicated whole-stream diagnostics.
Assign each image once by cell and ID, replicate contributions to intersected
tiles, and accumulate in ascending cell then source order. Same arithmetic
and complete incident neighborhoods give identical split pixels.

Mask bits follow the header. Counts are per rejected cell per reason except
halo, counted per affected pixel. Rejections mark conservative detector
bounding boxes expanded by stamp radius. Valid spill survives even over
capture. Strict use excludes every flagged pixel. An incomplete query may
already have emitted provisional contributions. A clear mask describes
only the supplied mesh and candidate contract, never higher winding coverage.

For S sites and C cells including guard, P tile pixels and B candidate rows
per query, storage is O(S+C+P) plus caller index and batch. The sink uses
constant row scratch. Pixels cost 28 bytes each on typical platforms, plus
48 when split. Ordered maps and sorting cost O((S+C) log(S+C)), followed
by queries, O(B) per cell for filtering and O((2r+1)²) per image and
rejection footprint. No complete image list is retained. Dimension, site,
cell and candidate limits throw on overflow or invalid input. Allocation
failure propagates. No fallback or silent flux cap.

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

## Native targets and test ownership

The Kokkos-enabled RayTracer library owns the camera and background
interfaces, integration, host dispatch and sessions, requests and tables,
fixed screen, shared sampling and diffuse filtering. ReferenceRays and
ReferenceBeams are supported validation interfaces. TraceSession uses
ReferenceRay and the bindings expose both reference tracing functions.
Keep these interfaces in RayTracer. With Python bindings enabled,
PyRayTracer links RayTracerCore and provides spectre.RayTracer._Pybindings.

Put a new production primitive in src/ParallelAlgorithms/RayTracer.
Register its sources and headers there and add the matching Test_ file
under tests/Unit/ParallelAlgorithms/RayTracer. The main Test_RayTracer
driver also prepares the separate Test_TraceSessionRuntime process.
The source and background suites retain their own executables.

Keep experimental solver fragments in support/BeamVariation. Put tests
that include them under tests/Unit/ParallelAlgorithms/RayTracer/Research
and register them in that directory's CMake list. Test_RayTracerResearch
links RayTracer privately and uses the standard Catch test main. Both
test drivers participate in unit-tests. The research cases keep their
existing Unit.ParallelAlgorithms.RayTracer names, so build both drivers
before running the whole selection. The native library and extension
do not ship the private generated solver or the test executables.
The Python study modules and legacy entry points still ship by default.

From a configured Ninja build with Kokkos and Python bindings, use

```sh
ninja PyInformer PyRayTracer Test_RayTracer Test_RayTracerSources \
  Test_RayTracerBackgroundSpacetimes -j4
ctest -j1 --output-on-failure -R '^Unit\.RayTracer\.Python\.NativeDependencies$'
ninja Test_RayTracerResearch -j4
ctest -j1 --output-on-failure -R '^Unit\.(ParallelAlgorithms\.)?RayTracer(\.|$)'
```

NativeDependencies checks configured sources, direct links, explicit
target dependencies and literal project includes. Keep any new native
consumer in the target list in the RayTracer test CMake file. For a
generator-specific check, inspect `ninja -t inputs Test_RayTracer`,
`ninja -t commands PyRayTracer` and `ninja -t deps` for the relevant
objects. Check actual compiler inputs as well as search paths. Never
use study artifacts as prerequisites for production tests.

### Sparse analytic compatibility probe

ScreenTiles mode 3 is an opt-in, local trajectory experiment. It accepts
a centered 256 by 128 panorama, tile side 32 or 64 and Verify 0. Supply
a private working directory with a file named `ScreenRequests.txt` under
16 KiB. The whitespace-separated fields in order are

- Dimensionless spin along z (0 or 0.999), coordinate epoch and inertial
  position (three components).
- Four contravariant tetrad legs in time, x, y, z order for each leg.
  Supply velocity, forward, up and right, in that order.
- Integration batch size (1 through 8), distinct ID count (1 through 256)
  and that many unsigned IDs. Centers use the row-major pixel number.
  Direct samples use 32768 plus the physical C8 key.

Set Frame to the unsigned 64-bit FNV-1a hash of all file bytes shifted
right one bit. This configuration check assumes trusted local input.
For each generation reserve one solve for every ID before starting the
executable. Keep OpenMP and numerical libraries single-threaded. The
observer is supplied at one event. The background has unit mass and
zero boost. The full sphere uses 220 time units of lookback, radius
100, log energy limit 5, both tolerances 1e-9 and stored-component
DOPRI5. The compact Kerr backend uses InternalF1 for the two tangent
columns. There is no center restart. An energy or time stop is incomplete.

Each tile owns a fresh plan and immutable results after publication.
A continuation runs only on the physical owner. Publication completes
before the first pull. Chunk controls messages independently of the
integration batch. Only the parent pixel and its four folded neighbors
are probed. A consumer reconstructs selected contributions, preferring
a direct result where present even under reverse delivery. The diagnostic
moment is a sum of available x components over the partial set. It has
no photometric meaning. Release follows the consumer barrier. Active
migration is disabled. Fault 1 throws before commit and Fault 2 truncates
a reply. Treat any exception or missing generation completion as a failed
process. The probe emits detailed local diagnostics and produces no image.

### Fixed-count analytic frames

Mode 4 uses the same camera, integrator and frame token as mode 3.
Use a private output directory, Width 256, Height 128, Side 64, Frames 1,
Chunk 512, Verify 1, Fault 0 and Capacity 2147483648. Leave
AvoidGlobalProc0 false. Shuffle 1 requires a different assignment.
Use the same spin, event and tetrad fields in `ScreenRequests.txt`,
followed in the legacy format by these unsigned decimal integers

- Generation, pilot flag and fixed number of ordinary keys.
- Digests of the entire AM-Sigma order, its selected prefix, the bitmap
  and the live score fields, in that order.

Keep the file below 4096 bytes. Each digest starts at 14695981039346656037.
For each 64-bit word, XOR it into the accumulator and multiply by
1099511628211 modulo 2^64. Use physical IDs for both order digests.
Bit q modulo 64 of word floor(q/64) marks a purchase. In increasing q,
hash the binary64 bits of A, W, M, sigma and severity, using -1 for
absent optional values. These comparison values must be obtained
independently. They can veto a decision and cannot provide a key.

Reserve 32768 centers and 10929 ordinary samples for spin zero or 6929
for spin 0.999. This reproduces two historical counts. It provides no
prospective query cap. Pilot 1 uses only the first eight rows and
columns of each tile (512 centers in total) and eight ordinary keys.
All other pilot donors are incomplete placeholders. Pilot output tests
communication and arithmetic only.

Preparation records actual placement. Owners trace one member per
continuation, then publish boundary mixtures. Each render destination
pulls centers and reverse dependencies with one outstanding credit.
The legacy sorter alone sees all scores. It acknowledges 512 at a time,
checks all four digests and saves the native 64-bit order in
`order_GENERATION`. The controller keeps one global bitmap. It extracts
one byte per owned pixel in rectangle row order, with bit j naming
physical sample 8p+j. Each owner checks the logical destination, frame,
generation, layout, byte length, population and checksum. All owners,
including those with no purchases, acknowledge installation before any
ordinary work starts. Only owned keys may be queried in an OwnerMask.

After the ordinary barrier each destination pulls its selected local
keys and every distinct nonlocal key in its stencil. A direct reply
echoes the ordered subscription and packs one decision bit per entry,
least significant bit first. Only set bits consume five terminal fields.
A clear bit leaves the prediction intact. A selected incomplete terminal
replaces it. Even a wholly negative reply must match the outstanding
credit, flags, payload length and checksum. Missing replies leave the
credit pending. The owner retains immutable results until all consumers
drain. Repeated preimages still contribute through every original tap.

Admission includes retained decisions, bounded install copies and
active subscription buffers in addition to parked stencils, records
and the central sorter. The MASK log gives wire bytes, payload size,
capacity, population and checksum. RUN reports decision capacity in
bytes. SUBSET records the reply bits as hex in byte order. DIRTY lists
the pixels recomputed in local row order. No service call solves a
trajectory.

The native double rows in `baseline_GENERATION_ID` contain p, solid
angle, unknown fraction, eight preview, eight strict and eight flux
channels, then sky xyz, excursion and assessment for each C8 slot.
The corrected `tile_GENERATION_ID` rows start with p, tap count,
denominator and mixture, then the same 25 photometric fields and
eight groups of q, A, W, M, sigma, severity and selection flag.
Channels are white, directional RGB, checker and three bands. Preserve
unknown fractions and NaNs. A black preview alone cannot identify a
physical absence. Keep the order, tile files and log together. Treat a
missing VALID line as failure and never retry an uncertain dispatch.

### Single-host tile studies

Modes 5 (event replay) and 6 (timed analytic frame) are opt-in study
paths. They use the mode 4 configuration and output contract with
square sides 16, 32, 64 or 128. Keep the pilot flag zero except for
side 64. Append the number of complete members per continuation
(1, 4, 16 or 64) to the mode 4 request text before computing Frame.
Each member completes synchronously with independent scratch. A
continuation never waits synchronously for a remote credit.

Shuffle 0 and 1 retain cyclic and seeded shuffled ownership. Shuffle 2
maps row-major tile i to eligible worker floor(i workers / tiles).
Shuffle 3 requires one additional positive integer weight per tile
in the request, in tile order. Assign tiles in decreasing weight order,
breaking ties by increasing tile ID. Choose the eligible worker with
the smallest accumulated weight, breaking ties by increasing PE.
Weights must be available before placement. They never affect ranking.
Use Capacity 2147483648, Verify 1, Frames 1, Chunk 512 and Fault 0.
One active slot per occupied PE covers temporary work. Parked tiles
retain their records. Numeric requests use the serial sort.

Replay requires trusted native binary files named events_ID for each
tile ID. Rows consist of the encoded ID, two fractional camera indices
and the 88 diagnostic fields following those indices in a COMMIT line.
Write native doubles, first in increasing owned center ID, then in
increasing selected ordinary ID. Skip pilot placeholders. The request
must match the captured camera and selection contract. Replay
reads an ordinary row only after ranking. The dispatch allowance is
closed during replay. The restored_ID streams are for comparison with
the original input. Stored work counters describe the captured solve.
Replay performs zero solves.

BEGIN, END and SORTED use a process-local steady clock. RUN includes
the actual thread, member count, action count, elapsed endpoints,
summed member-action time and maximum action interval. A zero-member
tile still acknowledges its stage. FORWARD and REVERSE can overlap
across tiles. WRITE measures the buffered corrected output within FILTER.
RECEIPT elapsed time includes service and scheduling. It can overlap
useful work and must not be subtracted as idle CPU time.

### Owner-local AM-Sigma selection

For distributed selection in modes 4, 5 and 6 replace the four numeric
digests following the fixed count with `Radix1 decisions fields`.
Keep the preceding request fields and any batch and placement suffix.
Recompute the frame token over the entire file. Existing numeric inputs
retain the serial sort, all four original vetoes and global order file.
Only mode 5 also accepts `Radix1Free` in place of the four digests.
This explicitly omits the external veto for solver-free experiments.

Both Radix1 values are unsigned decimal words derived independently.
Use the word hash above on each tile. For decisions hash the target
count, generation, width, height, side, logical tile ID, then each
packed OwnerMask byte as a separate word. For fields hash tile ID
then each owned score's five words in local row and slot order using
the same absent-value convention. XOR the owner hashes separately
for decisions and fields. These values can only veto the final result.
For a full-order check reconstruct the scores from corrected tile rows
offline and run the native comparator. No global order file is produced.

After the render barrier each tile scans its frozen scores for one
prefix digit per reduction. Compare tier, descending applicable M or
sigma (zero for the tail), descending W, then ascending physical ID.
A takes precedence even without sigma. All numbers must pass the
original finite and range checks. Descending fields complement the
nonnegative binary64 bits after mapping either zero to positive zero.
Each eight-byte field uses most significant byte first.

The controller broadcasts the next prefix only after receiving a full
checked integer reduction. A final reduction verifies counts before,
at and after the cutoff, installed population and optional commitments.
All tiles contribute, including those with zero matches. Direct work
opens only on success. The owner and subscriber contract is unchanged.

SELECT_BEGIN, ROUND and CUTOFF delimit selection. KEY records the
cutoff bytes. LOCAL reports installed capacity, count and both hashes.
Timed distributed output streams one corrected row at a time. ROW_IO
measures those writes separately from the final WRITE close.

### ScreenTiles storage lifetimes

Each destination closes its receipt plan on the final matching reply.
It moves the sorted halo into the reverse pass. Transpose consumes
that list and the returned mixtures. Baseline output consumes the last
predictions. A parked destination retains lights,
scores, mixtures and pixels through correction. Corrected rows require
all five original score fields even after membership validation.

Local render completion leaves the owner available for center and
reverse pulls. The first distributed selection round or a checked
legacy install follows the global render barrier. At that point the
owner checks its completed center population, keeps the count for
ordinary authorization and retires the records, strips and old pull
ledger. Later pulls on these streams fail. The direct mask, terminal
records and direct ledger survive local correction until Release.
Synthetic runs keep their strips until the next Prepare or teardown.
The admission ceiling still covers the original overlap.

For diagnostic accounting set `SPECTRE_SCREEN_STORAGE=1` before
launching. STORAGE reports monotonic seconds, generation, tile, phase
and logical/reserved byte pairs in this order.

- Strip, pending IDs and placement costs, record fields, record map
  values, served pull tuples, mask.
- Stencil, input and halo IDs, received values, receipt plan.
- Predictions, light, scores, mixtures, pixels.

TEMP measures selected transient buffers. CONTROL_BYTES reports
schedule capacity and the sizes of Totals and Selection. ISSUED,
SERVICE_BYTES and ARRIVAL delimit the outstanding packet per
destination. SERVICE_BYTES also updates the owner's tuple count in
bytes. Charge shared data once at its owner. These samples omit
allocator metadata, tree links, runtime transport copies and stream
internals. They supplement the admission model and process RSS.

### Stencil policy and admission

For modes 4 through 6 add `StencilPolicy: Regenerate` under `ScreenTiles`
to release primary geometry after transpose and successful baseline
output. Every owner reconstructs once inside its existing Correct slot,
before forming subscriptions. Even zero local purchases can leave remote
changes. Sorted keys recover the same light indices. Row order, aliases
and weight arithmetic are unchanged. Retain keeps the original stencil
through corrected output. Single-pass modes have no parked stencil.
Remove the obsolete SPECTRE_SCREEN_STENCIL variable before launch.
STENCIL logs the configured policy and eligible PE count. GEOMETRY
telemetry gives tile, operation, times, primary capacity and additional
target or outer stencil bytes. Construction scratch is budgeted separately.

Use `screen_tiles::plan_storage` from ScreenTiles/Admission.hpp for a
constant-space check without a pose, requests or solver. Pass total PEs
and the number excluded by ResourceInfo. Use Streaming for modes 0–3,
Radix for distributed selection and Legacy for serial selection.
The plan reports stage allowances, combined image bytes and an upper
bound on occurrence count. Call `admit(Capacity)` with aggregate bytes.
The maximum stage must fit, including all resident owners and every
potentially simultaneous active slot. Prepare uses the same eligible
count, and placement retains the original PE numbers.

Choose Capacity explicitly after leaving headroom for runtime, stacks,
solver internals, allocator overhead, I/O and the OS. The planner
assumes a 64-bit build and the current container growth behavior.
It charges all application storage to one aggregate budget regardless
of placement. Check the most heavily loaded process and node separately
when splitting a job. No installed-memory discovery or per-PE division
is performed. A successful plan alone grants no permission to solve.
The analytic and replay inputs remain restricted to the original
256 by 128 pose, generation, selection and event contracts.

### Limiting ordinary launches

For modes 4–6 set one optional scalar in the ScreenTiles group.
For example, to authorize up to one tenth of the physical C8 keys,
add this line alongside the required settings.

~~~yaml
  # Cap ordinary attempts at floor(8 × Width × Height / 10).
  DirectBudget: CountV1 Fraction 1 10
~~~

Alternatively use `DirectBudget: CountV1 Absolute 4096`. Use unsigned
decimal integers. An absolute cap must fit the population Q = 8WH.
Fractions require 0 ≤ numerator ≤ denominator and positive denominator.
The integer calculation rounds down once. Omission or `Legacy` reserves
Q ordinary records. The limit excludes tangent centers and counts
distinct physical launches, including incomplete terminals. Repeated
filter uses consume no attempts. Failed callbacks stop progress.
The limit permits no retries and makes no metric-query guarantee.

An existing exact request keeps its original count and vetoes. A cap
below that count rejects the request before array insertion. For
solver-free mode 5 only, keep the same pose and replace the remainder
of ScreenRequests.txt with e.g. `17 0 Prefix1 16` for generation 17,
pilot off and batch 16. Keep placement weights if required. Recompute
the Frame token. Prefix1 requires CountV1 and selects exactly its limit,
including zero or the whole population. Provide trusted per-tile replay
files for the selected prefix in increasing physical ID order after the
centers. Missing or mismatched records fail. Prefix1 cannot launch a
solver. No count version overrides historical replay identities.

BUDGET reports sampling version, budget kind, numerator or absolute
count, denominator, resolved ceiling, requested count and selection
path. BOUNDARY_MISSED reports the unselected boundary population at
the distributed cutoff. DIRECT_COMMITTED counts completed ordinary
records, including restored records during replay.

Pass the same DirectBudget to plan_storage after the chunk argument.
The plan charges 384 bytes per authorized ordinary record across all
owners. Candidate-sized lights, masks, ledgers and active work remain
independent of this cap. Lowering it cannot reduce the render stage.
Capacity failures never shorten a prefix automatically.

### Set up an HDF5 camera in ScreenTiles

Start with
[ScreenStill.yaml](../../tests/InputFiles/RayTracing/ScreenStill.yaml).
Change `Camera.Resolution`, aim the observer and choose a refinement
budget. [ScreenExpert.yaml](../../tests/InputFiles/RayTracing/ScreenExpert.yaml)
spells out the same physical observation and all execution defaults.
Use a private working directory and absolute source and build paths.

~~~sh
inputs="$S/tests/InputFiles/RayTracing"
"$B/bin/charmrun" ++local +p1 "$B/bin/ScreenTiles" \
  --input-file "$inputs/ScreenStill.yaml" --check-options
"$B/bin/charmrun" ++local +p2 "$B/bin/ScreenTiles" \
  --input-file "$inputs/ScreenSelfTest.yaml"
~~~

The first command checks the physical input. Removing `--check-options`
from that command starts photon integrations. The second command runs
[the self-test](../../tests/InputFiles/RayTracing/ScreenSelfTest.yaml)
with injected answers and publishes synthetic data. Choose exactly one
of the following under `ScreenTiles`.

* `Task: Render` integrates photons and writes HDF5 Image 2.0.
* `Task: Validate` checks events, launches and storage without integrations
  or publication. Use this first when increasing the resolution.
* `Diagnostic: Synthetic` exercises selection, transport and publication
  without integrations. These pixels have no physical interpretation.

#### Choose celestial backgrounds

Every `Task: Render` and `Task: Validate` input requires this map under
`ScreenTiles`. Leave `Background.KerrSchild`, the observer, and sampling
independent. To migrate an old physical input and keep its science, add

~~~yaml
  Rendering:
    PredictedLightStorage: Retain
    Backgrounds:
      - UniformWhite
      - CelestialDirection
      - BlackWhiteCheckerboard
      - AnalyticGalacticPlane
~~~

Use `Rendering.PredictedLightStorage: Retain` for reference jobs, including
copies of older Urania inputs. The independent `Parallelization.StencilPolicy`
controls filter geometry and defaults to `Regenerate`. To regenerate C8 light
as well, change just the light setting in the maintained still example.
From a fresh directory with the Release bin directory on PATH, run

~~~sh
sed 's/PredictedLightStorage: Retain/PredictedLightStorage: Regenerate/' \
  "$S/tests/InputFiles/RayTracing/ScreenStill.yaml" > regen.yaml
charmrun ++local +p1 ScreenTiles --input-file regen.yaml
~~~

Regeneration requires one Charm node, Perspective with Margin, regenerated
stencils, TileSide 32, MaxRecordsPerMessage 512, WriterSlots 1 and no
diagnostic fields. It supports stills and trajectories with any nonempty
analytic background selection. After initial filtering it drops light
including colored samples, keeps primary records through peer service and
repeats the center exchange under the correction grant. It does no extra
integration or selection. The managed memory bound includes simultaneous
primary and ordinary maps. Actual process memory can differ.

Check both policy names on the Parallelization line and the admitted
renderer bound in bytes at startup. Set `Logging: Quiet` inside the existing
`Output`. Keep the original input
sealed. Pin the new YAML and executable separately and start in a fresh
directory. Even an equivalent reordering changes the exact deck pin for
both Centers and Rays checkpoints. Never resume an old checkpoint with a
new binary or a changed deck. A missing selection cannot be restored
from a snapshot.

Select one to five distinct entries. For a single signal replace the list
by `Backgrounds: [AnalyticGalacticPlane]`. For a matched pair use

~~~yaml
  Rendering:
    PredictedLightStorage: Retain
    Backgrounds: [BlackWhiteCheckerboard, ColoredCheckerboard]
~~~

Storage and product identity use the following order regardless of input
order. The linear means vary fastest within each pixel.

| YAML | Stored components | Visualization alias |
|---|---|---|
| UniformWhite | white | white |
| CelestialDirection | dirR dirG dirB | direction |
| BlackWhiteCheckerboard | checker | checker |
| AnalyticGalacticPlane | bandR bandG bandB | band |
| ColoredCheckerboard | coloredR coloredG coloredB | colored |

White gives unit sky intensity. Direction encodes each Cartesian source
component as 0.5 + 0.4 times its value. The monochrome pattern uses even
parity of the sum of floored longitude and latitude in degrees. The band
uses the fixed analytic diffuse functions in DiffuseFilter.cpp. It has
no measured stellar photometry.

The colored pattern follows the local reproduction of James et al.,
Class. Quantum Grav. 32, 065001 (2015), Fig. 10a, in
`Visualization/Python/RenderBlackHole.py` under `src`. Use
`linear_sky_colors` as the oracle. Directions are right-handed with
polar angle from +z and longitude from +x towards +y. Normalize before
acos and wrap atan2 into [0, 2 pi). Floor into eight polar bands and
16 longitude sectors of 22.5 degrees. White borders extend strictly
less than 0.0375 cell from each edge. Within 0.0125 cell of a polar
edge the final half of each of four periods per sector is black,
including its start. Dashes override white. At either axial pole use
the same atan2 rule. Decode the historical sRGB palette into linear
intensities before filtering. Floating-point angle rounding can choose
either side of a discontinuity. No camera transformation is applied
to the sky.

All backgrounds use the same reconstructed and corrected directions,
C8 decision bits, weights and unknown support. One correction replaces
the shared sample for every selected source. White remains an internal
closure check. The renderer keeps the eight historical working slots
and allocates three extra doubles per local sample only for the colored
sky. Omitted signals take no space in the stored means. Image 2.0
binds the complete selected groups, linear space, model units, component
roles and four assessments to the observation. Writers use canonical
order. Readers locate each component by its descriptor. Use the command
`TestScreenImage channels`
with the published path for verified component names.

The solver-free synthetic and replay fixtures retain their fixed layouts.
Legacy PhysicalFrame Render and Validate require the historical four. Use the
modern Task interface for selectable HDF5 output. Exposure remains the
scientific identifier `instant`. Choose display gain, a tone curve and
PNG output only in [render-image](ScreenTilesVisualization.md).

#### Future catalogue input

This example is **reserved and rejected before dispatch**.

~~~yaml
  Rendering:
    PredictedLightStorage: Retain
    Backgrounds:
      - CelestialDirection
      - StarCatalog:
          File: /data/sky/catalog-manifest
~~~

File would identify one verified descriptor. Its schema and authenticated
metadata would identify backing products, coordinate frame, epoch and
time scale, units, photometry, provenance and masks. Independently
labelled entries could share the same integrations. No filename chooses
a model. Any configurable observation epoch, frame rotation or other
physical choice would need an explicit YAML field with units.

Synthetic Sky v2.1 uses SyntheticCatalog.stream, a completed manifest
and 200 binary blocks of 48-byte records. Use SyntheticSky.inertial and
attenuated relative XYZ. Preserve unsigned IDs. The synthetic recipe
has no measured flux or physical catalogue epoch. Ignore its display
settings for scientific means. The separate Gaia DR4 deep and exterior
GSC11LE! bases use signed IDs, ICRS J2017.5 TCB, G/BP/RP rates in
electrons per second, and linked provenance. Verify each base, ordinal
alignment, GSCFit1 model, response pins and validity flags separately.
See [catalogue contracts](StarCatalog.md). No conversion is implied.

A future backend must discover point sources on the shared source
footprints, resolve visibility and deposit their integrated flux before
tile publication. Existing diffuse means cannot recover individual stars.
There is no stellar backend or analytic fallback here.

#### Camera and refinement

Use Cartesian ingoing Kerr-Schild coordinates with the hole centered at
the origin. With G = c = 1 use the same unit for mass, time and length.
`Background.KerrSchild` takes positive `Mass` and signed dimensionless
`SpinZ` with magnitude below one. Keep `Camera.Resolution` in visible
[width, height] pixels. Rows increase downward. Choose either
`Projection: FullSphere` (even width at least four, height at least two)
or the expert deck's `Perspective` with a horizontal opening in (0, 180)
degrees. Square pixels determine the vertical opening.

For `Camera.Observer` set the global unsigned 64-bit `Frame`, coordinate
`Epoch` and Cartesian `Position`. Aiming uses a coordinate target `LookAt`
and roll reference `Up` projected into the rest frame. Use `Motion: Static`,
`Prograde` or `Retrograde` for stationary or circular timelike motion.
Circular motion requires z = 0. For dx/dt use for example
`Motion: {CoordinateVelocity: [0, 0.1, 0]}`. Alternatively replace Motion,
LookAt and Up together with `FourVelocity`, `Forward`, `Top` and `Right`
in (t,x,y,z) components. Supply a future-directed orthonormal tetrad.

[ScreenSequence.yaml](../../tests/InputFiles/RayTracing/ScreenSequence.yaml)
replaces Observer with `Camera.Trajectory`. Supply a nonempty list of
explicit tetrad events under `Events` without a clock. For a known clock
use `TimedEvents` with a `ProperTime` per event and a sibling `ClockOrigin`.
Frame, Epoch and any proper times must each increase strictly. No axes
or clock readings are transported or inferred. Each frame drains before
the next starts. Allow one generation increment per event.

`Refinement.SharedSamples` controls extra ordinary launches beyond one
tangent center per traced cell. FullSphere uses CountV1 with N = 8WH.
Perspective uses EligibleV1. Clip traces WH centers. Margin traces
(W+4)(H+4) centers and includes exterior C8 samples within two pixels
of a visible pixel center. `Fraction: [A, B]` takes floor(NA/B) once
using integer arithmetic with 0 ≤ A ≤ B and B positive. Use `Count: K`
for a fixed count from zero through N. These are shared samples, so
a tenth of the population need not affect a tenth of the pixels.
AM-Sigma selects the adaptive prefix with physical ID breaking final
ties. The still example has 3536 centers, N = 27271 and K = 2727.
Both integration work and storage can increase with K.

#### Integration, resources and provenance

Keep all stopping conditions explicit. `Integration.SourceRadius` must
enclose the observer. `Lookback` bounds elapsed coordinate time into the
past. `EnergyLimit` bounds the log of Eulerian energy relative to launch.
`EscapeRadius: None` disables outward stopping. A numeric radius must be
positive. `Numerics: Standard` selects Standard-v1 with absolute and
relative tolerances 1e-9 and limits of 12000 trials, 90000 queries and
150000 root work units per member. Use `Numerics.Custom` to set all five.

Omit `Parallelization` or override individual settings. The defaults are
shown in ScreenExpert. For example, `Parallelization: {TileSide: 7}`
changes only tiling. The three independent limits are as follows.

* `MaxRecordsPerMessage` limits each packet to 1–512 records.
* `MaxTrajectoriesPerAction` bounds work before yielding to Charm++
  to 1–64 members.
* `RendererMemoryLimitMiB` budgets managed renderer storage across all
  PEs in this process. It neither caps RSS nor allocates per PE. Positive
  integer MiB are multiplied by 1048576 with overflow checks. There is
  no host scaling. For an exact byte budget use
  `RendererMemoryLimitBytes` instead. Supplying both units is an error.

Tile side is 1–32 and writer slots are 1–64. Regenerate trades stencil
recomputation for memory. Retain keeps stencils. Placement can be Cyclic,
Block or Shuffled. Only Shuffled uses Seed, which leaves sampling unchanged.
Only PlanningWorkers accepts Auto in this group. It uses runtime workers.
A positive override is available for Validate. Keep the resolved input
summary with the deck. It records defaults, numerical version, exact
counts, execution settings and each event before runtime admission.
Image 2.0 stores configuration references. The later plan reports
runtime admission.

The diffuse test sky provides white, directional RGB, a checker and
three band channels on the source sphere. Unknown weight contributes
zero to preview means. Strict intensity and flux require zero unknown
weight. See the native HDF5 section below for the dataset layout.
Use unique Output identifiers. New Render and Synthetic inputs check
all final paths and attempt directories even during option checking.
A conflict stops the sequence before work starts. The writer still
enforces exclusive publication. There is no automatic skip or resume.

### Migrating older ScreenTiles inputs

Start from `ScreenExpert.yaml` and preserve the original settings.
Never run a synthetic control with `Task: Render`.

| Previous setting | Camera interface under `ScreenTiles` |
|---|---|
| Action | `Task: Render`, `Task: Validate` or `Diagnostic: Synthetic` |
| Background | `Background.KerrSchild` |
| Width, Height | `Camera.Resolution` in that order |
| Observer and Image.Frame | `Camera.Observer` including `Frame` |
| Trajectory | `Camera.Trajectory` with explicit legs, omit `Motion: Tetrad` |
| Image identifiers | `Output` with Directory, Run, Camera and Sequence |
| DirectBudget | `Refinement.SharedSamples` with `Count` or `Fraction` |
| Solver | `Integration` with SourceRadius and Numerics.Custom |
| Side | TileSide |
| Chunk | MaxRecordsPerMessage |
| Execution.Batch | MaxTrajectoriesPerAction |
| Capacity | RendererMemoryLimitMiB or exact RendererMemoryLimitBytes |
| Shuffle 0, 1, 2 | Placement Cyclic, Shuffled, Block |

Put scheduling controls in `Parallelization`. Copy Generation, Attempt,
Seed, WriterSlots and StencilPolicy. Use `PlanningWorkers: Auto` for zero.
Specify the original tile side explicitly when it differs from 32.
Replace TargetRadius with SourceRadius and a disabled EscapeRadius with
`None`. Preserve all five custom numerical settings. Keep the projection
to preserve the eligible population. For a clocked still use one timed
event with the resolved tetrad.

The old `PhysicalFrame` group accepts single observations for Replay and
non-HDF5 studies only. Flat controls under `ScreenTiles` still drive
request files, probes and protocol faults. Never combine these groups.
For historical runs use the recorded source revision, build settings,
original input and matching request or event files in a fresh directory.
Do not reuse archive output paths.

### One physical panorama

Use `Camera.Projection: FullSphere` and `Task: Validate` for planning.

Use geometric units with G = c = 1. Coordinates, time, mass and radii
share the same length unit. The Kerr–Schild hole is centered at rest.
`SpinZ` is signed Jz/M² with absolute value below one. The backend uses
a = M SpinZ. Inputs are never divided by mass. `Epoch` is Cartesian
Kerr–Schild coordinate time at camera frame zero. `Generation` is a
positive message and output identifier for one exposure.

For instantaneous motion replace the Observer group with e.g.

~~~yaml
    Observer:
      Frame: 0
      Epoch: 0
      Position: [10, 0, 0]
      Motion: {CoordinateVelocity: [0, 0.1, 0]}
      LookAt: [0, 0, 0]
      Up: [0, 0, 1]
~~~

Velocity is dx/dt. Static uses zero coordinate velocity and requires a
timelike stationary worldline. Prograde follows the sign of the spin
(positive for zero spin). Both circular choices require z = 0 and
a timelike orbit with r² = x² + y² − a². Stability is not required.
Camera projects the coordinate displacement to the target and the up
reference into the local rest space. Up determines roll. To supply
free fall or a transported orientation, use an already resolved event.

~~~yaml
    Observer:
      Frame: 0
      Epoch: 0
      Position: [2, 0, 0]
      FourVelocity: [1.5, -1, 0, 0]
      Forward: [0.5, -1, 0, 0]
      Top: [0, 0, 0, 1]
      Right: [0, 0, 1, 0]
~~~

This example assumes mass one and zero spin. All four contravariant
legs use (t,x,y,z). The first is future unit timelike. Forward, Top,
Right form a positive orthonormal triad. The camera checks the local
metric without changing supplied legs. This interface never evolves
a worldline. Supply each event separately.

FullSphere uses 360 by 180 degrees even at 4:3. Center looks forward,
columns increase rightward and rows downward. Each p = yW + x gets
one tangent center. C8 node q = 8p + slot uses the edge coordinate
minus half a pixel on each axis. Longitude wraps and polar reflection
shifts longitude by half a turn. C8-r0-v2 extends the address range
above 2²⁴ pixels. Physical records use p and WH + q. CountV1 selects
exactly the specified prefix of the distributed AM-Sigma order.
Absolute zero still authorizes every center in a live render.

CompactKerr uses internal analytic tangent derivatives. The target is
a coordinate sphere enclosing the observer and its radius sets the
beam length scale. Lookback bounds past coordinate time. EnergyLimit
bounds log(E/E_camera_launch) using Eulerian energy along the ray.
EscapeRadius None disables the optional outward stop. First events
retain the existing chronological rules. A cutoff can leave light
incomplete. Preview assigns zero to that weight without renormalizing.
Tolerances control adaptive error. Trials, metric queries and root
work are separate positive per-member limits. There is no center
restart, retry or global query scheduler.

The following settings apply only to diagnostic `PhysicalFrame` inputs.

|Action|Behavior|
|---|---|
|Validate|Check event, sample launches and admission on one control tile|
|Synthetic|Exercise all stages with injected unit-sphere answers|
|Replay|Restore historical Radix1 records under denied dispatch|
|Render|Authorize live tangent centers and selected ordinary launches|

Only Render authorizes integration. Live qualification is pending.
For Validate, `PlanningWorkers` above zero additionally models that
many eligible PEs. Otherwise omit it or set it to zero. VALIDATED
prints width, height, planned bytes, C8 version and whether tile
output fits the selected writer limit. Comparison supports planning
only above 196608 pixels. Capacity is aggregate renderer bytes.
Shuffle defaults to 0 (cyclic) with seed 113. Use 1 for a seeded
permutation or 2 for blocks. Admission accounts for excluded PEs.
Use an empty writable working directory per execution. Existing
baseline and final tile files are protected against name collisions
at preflight. Do not share an output directory with concurrent jobs.

PHYSICAL prints descriptor version, trajectory, sampling and decision
digests, center and direct counts and actual admission bytes. These
consistency checks provide no authentication. Execution placement,
batch and stencil storage do not change the physical sample identity.
Only the diagnostic Replay action requires a matching `ArchiveToken`,
historical ScreenRequests.txt and owner-local events files. Keep the
original generation, batch, 256 × 128 layout, exact pose, numerical
settings, selection count and digest vetoes. Use the historical modes
for older requests and sparse probes.

### Serial perspective footprints

`ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp` provides a serial
square-pixel layout in `ray_tracing::screen`.
For an existing event and background, use

~~~cpp
using namespace ray_tracing;
const screen::PerspectiveFilter grid(
    width, height, horizontal_degrees, screen::PerspectiveBoundary::Margin);
auto camera = Camera::from_observer(event, grid.projection(), {width, height},
                                    true, duration);
background.initialize(camera.time_bounds(0));
camera.initialize(0, background);
const auto p = grid.cell(0, 0);
const auto center = grid.direction(camera, grid.center(p));
const auto sample = grid.direction(camera, grid.sample(8 * p));
const auto momentum = camera.launch_momentum(sample.direction);
const auto variation =
    camera.launch_variation(center.direction, center.tangents[0]);
~~~

Use degrees strictly between 0 and 180. The vertical angle follows
from the visible aspect and focal length. The constructor rejects
unresolvable slopes and cell counts. Each positive axis is limited to
2²¹−2, with at most 2²⁶ cells including the margin. Integer Camera indices
are centers. The fractional sample already includes the half-pixel
conversion. Its two coordinates increase right and down.

Use `PerspectiveBoundary::Margin` for an uncropped optical field or
`PerspectiveBoundary::Clip` for a detector with finite support. Bind
PerspectiveC8-v1 IDs to the event, solver, visible dimensions and
horizontal angle. Visible cells come first in row order. Margin appends
two rows above and two below, each including the corners, then the left
and right two columns in each visible row. C8 key `8 * cell + slot`
uses the same digital shift stream for both policies. Keep the boundary
choice in the filter identity. Never look up these IDs in a sphere cache.

Pass a table of `8 * grid.cells()` diffuse terminals to
`grid.filter(visible_pixel, terminals)`. Only referenced entries are
read. Supply a real outcome for each positive tap. A missing record or
failed solve is an error. A model absence contributes known zero, while
a numerical miss or incomplete outcome keeps its geometric weight and
makes the strict mean and flux unavailable. Use `preview_zero` with
`unknown` for display. The inclusive radius-two Gaussian is measured in
output pixels. Its weight includes the pinhole solid-angle density and
one eighth for C8. The visible pixel's integrated solid angle converts
the mean to flux. The older calibrated gather uses screen weights and
a midpoint area estimate and has a separate contract.

### Distributed perspective frames

For Comparison only, use the
[deck](../../tests/InputFiles/RayTracing/Diagnostics/ScreenPerspective.yaml)
in an empty working directory. Set S to the absolute source root and B to
the absolute build root. Run the local multicore executable with

~~~sh
export OMP_NUM_THREADS=1 OMP_MAX_ACTIVE_LEVELS=1 OMP_PROC_BIND=false
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
fixtures="$S/tests/InputFiles/RayTracing/Diagnostics"
"$B/bin/charmrun" ++local +p2 "$B/bin/ScreenTiles" \
  --input-file "$fixtures/ScreenPerspective.yaml"
~~~

In PhysicalFrame replace the panorama projection and budget together.

~~~yaml
# Keep the same centered observer and visible resolution.
Projection:
  # Square pixels with f = Width / (2 tan(horizontal angle / 2)).
  Perspective:
    # Full opening in degrees. Vertical opening follows the aspect ratio.
    HorizontalDegrees: 90
    # Default Margin. Clip restricts the Gaussian to visible cells.
    Boundary: Margin
# Globally select one tenth of distinct keys with positive influence.
DirectBudget: EligibleV1 Fraction 1 10
~~~

Use positive visible dimensions, including odd sizes. The serial limits
above apply. The exterior belongs to the nearest visible tile, retaining
its actual camera coordinates. Four-neighbor assessment comparisons end
at the chosen rectangle. The outermost four corners still supply context.
Only visible targets contribute area or receive output. Margin requires a
scene outside the crop. Unknown exterior light remains unknown.

Set Execution.Action to Validate, Synthetic or Render. Validate checks
launches and aggregate capacity without scheduling samples.
Set PlanningWorkers to model another eligible worker count during
validation. Zero uses the runtime. Synthetic sends deterministic
records through the same owner, Radix, sparse correction and release
actions as the panorama. Neither mode starts a solver. Perspective
Replay is unavailable.

Render uses the supplied analytic observer event. In a separate copy
of the example set Action to Render to integrate C tangent centers
and K ordinary samples, including eligible exterior positions.
This starts 561 physical trajectories for the example at 18 by 11
with Margin and a tenth budget. Check capacity and budget first.
The live files use render_baseline_GEN_TILE and render_tile_GEN_TILE
with the same 67 and 85 binary64 fields per visible pixel as Synthetic.
GEN is the generation and TILE is the owner index. Unresolved rays
retain their weight and invalidate strict light. A zero-filled preview
cannot establish physical darkness.

Use a fresh generation and working directory for each execution. Keep
the explicit StencilPolicy, either Retain or Regenerate. Both produce
the same comparison rows. The diagnostic writer permits at most 196608
visible pixels. It writes baseline and tile files and logs exterior scores.
Set SPECTRE_SCREEN_INCIDENCE=1 for verbose per-tap diagnostic logging.

The EligibleV1 line gives center count C, slot count 8C, eligible count Q,
direct cap K and logical work C+K. Margin has C=(W+4)(H+4). Clip has
C=WH. Eligibility uses the nearest visible pixel center within two pixels.
Use EligibleV1 Absolute K for an exact prefix up to Q. Fraction A B
requires 0 ≤ A ≤ B and positive B and takes floor(QA/B) once. The
ordinary record index is C+q within the decision. Pull streams carry
center or C8 keys separately. Use the sampling identity for common
visible launches and the decision identity for filtered results.
FullSphere retains CountV1 and its own identities.

The Synthetic center classes in order are incomplete for x < 0,
known absent for y < H/4, numerical miss at x = W−1, otherwise crossing.
Crossings use forward sky and a rank-one angular derivative of length
1 + (cell mod 3). Directs use the launch direction except for keys
divisible by 29, which remain incomplete. This fixture tests changes in
availability. Its brightness has no geodesic interpretation.

### Compact owner images

The optional PhysicalFrame.Execution.Output is Comparison by default.
For FullSphere or grouped Perspective choose Compact to replace both
comparison files with a corrected image. See the solver-free
[compact](../../tests/InputFiles/RayTracing/Diagnostics/ScreenCompact.yaml).
Use a fresh working directory. Validate reports COMPACT_PLAN with
logical disk bytes, additional aggregate bytes, per-slot bytes and
tile count. The comparison limit of 196608 visible targets still
applies to Comparison. Compact retains the sampling, capacity and
executable constraints. Replay supports Comparison and HDF5.

Each owner writes one exclusive numbered shard in compact_GENERATION.
The controller checks the complete set after all releases. Consume
only a directory with a valid manifest and verified shards. Use
screen_tiles::compact_image::read with the expected Config from the
same build. Its callback receives the row-major visible index, Pixel
and final assessment fractions. Treat results as provisional until
read returns. This local protocol requires hard links. It offers no
interruption recovery or power-loss durability.

Each 112-byte record contains little-endian binary64 solid angle in
steradians, unknown weight, eight linear zero-preview channels and
four normalized assessment weights. Channel order is white, directional
RGB, checker and bands RGB. Assessment order is Crossing, ModelAbsent,
NumericalMiss and Incomplete. These weights classify the contributing
direct terminals or their center proxies. A crossing may lack a usable
prediction. Use the unknown weight for validity. At zero unknown weight
strict intensity equals the preview and flux is intensity times solid
angle. Otherwise both strict fields are NaNs. The original footprint
denominator is unavailable. Use Comparison for baseline, decision
diagnostics or per-key predictions.

### Grouped screen images

Choose `Execution.Output: Grouped` for rectangular v2 storage. The
[grouped](../../tests/InputFiles/RayTracing/Diagnostics/ScreenGrouped.yaml)
uses compute side 7 and storage side 16. RegionSide defaults to 256
and accepts 1 through 512. Keep the working directory private and on
one filesystem with hard links. Start with a fresh generation and
Attempt 1. Validate reports COMPACT_PLAN in the same units as above,
with a region count and space for scratch included in the disk plan.
Allow separate space for previous attempts and filesystem overhead.

Correct writes disjoint rows and selection bits to temporary files.
After every producer acknowledges, Release assigns each region to
one tile. Its PE checks the contributing fragments, writes the region
and reads it back. The controller checks the receipts and publishes
grouped_GENERATION/manifest by exclusive hard link. Retain that file
and all numbered .sti2 files in the referenced attempt directory.
Use screen_tiles::grouped::read with the matching Config. Even a Crop
validates every region. Discard all callback results on any error.

For an interrupted Synthetic job only, first confirm that every writer
has exited. Keep the generation, scientific input, build and storage
grid unchanged. Set RecoverFrom to the old attempt and choose a larger
unused Attempt. PE count and compute side can change. A valid published
frame returns GROUP_COMPLETE. Otherwise the job repeats global selection
and correction. Reuse requires identical decisions and regenerated
bytes. Treat all linked files as immutable. A missing decision forces
fresh region writes. Never edit an old attempt to repair a frame.
Recovery does not authorize physical work. Local process interruption
is distinct from power loss, migration and multi-node failures.

### Native HDF5 screen images

The standalone `ScreenImage` library stores an instantaneous Image 2.0
observation. Include `ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp`.
Use the native image reader below. Volume data has different geometry.

For a solver-free example, set S to the source root and B to the absolute
build directory. From a fresh writable working directory on one multicore
Charm node, run

```sh
deck="$S/tests/InputFiles/RayTracing/ScreenSelfTest.yaml"
"$B/bin/charmrun" ++local +p1 "$B/bin/ScreenTiles" \
  --input-file "$deck" --check-options
"$B/bin/charmrun" ++local +p2 "$B/bin/ScreenTiles" --input-file "$deck"
```

In `Output` supply a private `Directory` (up to 3072 bytes), `Run`,
`Camera` and `Sequence`. Use 1 to 100 ASCII letters, digits, dots,
underscores or hyphens per identifier. Keep the deck with the output
to resolve the configuration references. Set the global unsigned
64-bit `Frame` on the observer or each trajectory event.
`Parallelization` accepts `WriterSlots` (1 to 64) and a positive
`Attempt`, both defaulting to one.

For ScreenStill the public entry point is `images/front/frame-000000/frame.h5`.
A relative `Directory` resolves from the working directory. Use one fresh
working directory or output root per independent run or sequence. The
manifest retains both identifiers even though the path omits them.
The camera component retains ASCII letters, digits, hyphens and underscores.
Encode each other byte as uppercase `%HH`, including dots (`%2E`), percent
(`%25`) and separators (`%2F` for slash). This filesystem rule does not
extend the accepted YAML or Image 1.0 character sets. Frames use decimal
with at least six digits. Only the pair `instant` and `corrected` omits
both suffixes. Other pairs include both encoded components, for example
`images/front/frame-1000000/exposure-instant/pass-raw/frame.h5`.

`IMAGE_PATH` reports the planned frame directory. After commitment,
`IMAGE_MANIFEST,images/front/frame-000000/frame.h5` gives the usable path.
Split at the first comma. Output roots cannot contain line breaks. Check
`IMAGE_PUBLISHED`, `FRAME_DRAIN`, `IMAGE_DRAINED` and successful exit.
Open the exact manifest with the native image reader.

~~~cpp
const auto plan =
    screen_tiles::image::read("images/front/frame-000000/frame.h5");
~~~

Older manifests remain readable in place. For example, the old layout for
run `demo`, camera `front` and sequence `still` used lowercase hexadecimal
identifier bytes and an unpadded decimal frame number.

~~~cpp
const auto old_plan = screen_tiles::image::read(
    "images/run-64656d6f/camera-66726f6e74/sequence-7374696c6c/frame-0/"
    "exposure-696e7374616e74/pass-636f72726563746564/frame.h5");
~~~

Given a populated `Image`,
`screen_tiles::image::find_manifest(directory, image)` checks both exact
paths, verifies the unique winner and compares run, camera, sequence,
frame, exposure and pass. Ambiguity, corruption and mismatches are errors.
Explicit reads need no discovery.

Use trusted, private, case-sensitive roots with hard links. Keep mixed-version
writers in separate roots. Legacy checks use the requested run and sequence.
A winner in either layout blocks another publication. A failed attempt
reserves its number. Use a new attempt number for a retry. There is no
automatic restart. Preserve the whole frame subtree when moving an image,
including `attempt-N/pack-*.h5` and the intentional `pending.h5` hard link.
Only `frame.h5` selects the winning attempt. Never choose by directory order.

#### Plan retention and control logging

Set `ScreenTiles.Output.Logging` to `Quiet` in physical decks. This default
keeps validation, frame summaries, publication paths, failures and drain
messages. The independent `Diagnostics` option controls retention.

For a trace study, set `Logging: Comparison` under `ScreenTiles.Output`
on a dedicated copy before pinning it. Use the same setting on every
control, interrupted and restarted leg. Comparison includes per-solve
REQUEST_SOLVE, COMMIT and IO records and tile and transport traces.
Keep the full log private and require all expected evidence.

Legacy inputs put `Logging: Comparison` directly under `ScreenTiles`,
beside `Mode` or `PhysicalFrame`. The legacy `Execution.Output` selects
a storage format independently. Older binaries can default to verbose
output and may reject the legacy logging key. Rebuild before using it.

Logging affects execution only. Neither mode changes the physical
decision, selection proof or image identity.

To inspect a movie schedule, set `Task: Validate` and use this output block.

```yaml
Output:
  Directory: images
  Run: demo
  Camera: front
  Sequence: movie
  Diagnostics:
    - Fields: [Beam, Refinement, Endpoints]
      Every: {Interval: 60, Offset: 0}
      Frames: [0, 239]
```

Every event retains the mandatory image. The additional fields are
**estimates only**. Render and Synthetic reject nonempty Diagnostics,
even if no supplied frame matches. A rule needs at least one known
field and one selector. Use unquoted unsigned decimal integers without
leading zeros. Every starts at Offset (default zero), then repeats by
a positive Interval. Frames is a nonempty list of distinct global IDs.
Either selector matches. Matching rules combine their bits once per
event. With frames 0 through 239 the example selects 0, 60, 120, 180
and 239. No endpoint is implicit. Validate the full sequence to find
unmatched explicit IDs. They are harmless on a shard.

Retention v1 reports a mask (Beam 1, Refinement 2, Endpoints 4) and
estimated uncompressed bytes alongside each event. Image arrays use
50 bytes plus 8 per selected component per visible pixel (114 for the
historical eight). Choices uses one byte per traced center.
The hypothetical records assume 120 bytes per center for two tangent
columns and flags, 25 per eligible key for priority and 136 per center
or budgeted direct launch for endpoint states and flags. File metadata,
additional indexes, summaries and future scratch space remain unknown.
Only the existing renderer memory budget is enforced. The preflight
uses one worker for Auto. VALIDATED reports runtime planning with the
actual allocation or explicit PlanningWorkers.

Keep Run, Camera, Sequence, global Frame, instant exposure, corrected
pass and physics fixed when splitting a timeline. Generation and Attempt
identify execution tickets. They never enter the schedule.

#### Frame binding and single-lane memory

After resolution each Image event owns a fixed v1 plan. The plan carries
the mandatory image flag, selected mask, exact global ID, decision and
an association checksum. It covers Run, Camera, Sequence, clock metadata,
synthetic or physical model, instant exposure and corrected pass. The
decision already covers the tetrad, spacetime, solver settings, sampling
and direct count. The checksum detects accidental mismatches. It provides
no authentication. Changing a path, logging, placement or delivery ticket
does not select a new set of fields. Retain the complete input deck.

Read the `Lane` and `Retention` rows together. `rendererBytes` is the
peak renderer allowance for that event, including plan copies and
the capture arena. `estimated` is the file payload estimate. The
`planBytes` allowance reserves four control copies, pending plan capacity,
two copies per tile and twelve per active slot. The pending vector stays
on the controller. Its capacity can differ across input partitions.

For planning only, each v1 row starts with the global frame and owner
key (two unsigned 64-bit integers). A center row contains Beam (120
bytes), Endpoints (136 bytes) or both. Priority rows pad 25 bytes to
32. Purchased direct keys have separate Endpoints rows. A zero purchase
requires no direct buffer. These are internal sizes, with no public
file encoding.

`stageBytes` lists center, priority and direct allowances. Each active
worker gets one batch of scratch (one packet for priorities). At most
the minimum of active slots, WriterSlots and 64 credits can coexist.
Each reserves a 128-byte descriptor and four copies of a packet with a
64-byte header. Two shared packets cover writing and readback. Include
one coverage byte per address (all eight slots per center for either
sample stream), 4096 bytes each for index and control, and 64 bytes
for allocation alignment. Round each buffer to 64 bytes.

`captureArena` adds the largest stage once to each ordinary phase,
including correction with its existing image buffers. Reuse requires
a full drain. Reserve before producing, yield on exhausted credits and
return each submitted credit only after verified receipt or confirmed
cancellation. The internal mock exercises this contract. The public
renderer issues no capture credits. Mask zero reserves no capture arena.

Validate enforces these application allowances. Runtime queues, actual
companion storage, HDF5 overhead and total process RSS remain unqualified.
The plan transport is for a single invocation on a consistent build.
It does not enable checkpoint recovery or a new output format.

### Sequential camera trajectories

See `ScreenSequence.yaml` for a physical parse-only example. For a
solver-free run replace `Task: Render` with `Diagnostic: Synthetic`,
remove the physical `Rendering` block and
use a fresh output directory. Keep geometry, background, budget and
integration settings fixed. Use `Camera.Trajectory.Events` without a
clock, or `TimedEvents` with `ClockOrigin` and increasing `ProperTime`
on every event. Each entry supplies Frame, Epoch, Position, FourVelocity,
Forward, Top and Right. Frame and Epoch must each increase strictly.
Indices need not be consecutive. Supply the actual transported legs.
There is no interpolation or orientation reconstruction.

Use HDF5 with Validate, Synthetic or Render. Validate checks every event
and plans the common layout. Render starts physical integrations. Replay
accepts only the original single observation. Allow one generation per
event plus space for the final increment. ScreenTiles validates the full
prescription before starting, then uses a fresh adaptive budget per frame.
Each FRAME_DRAIN follows the tile releases and verified publication.
IMAGE_DRAINED marks final quiescence. A failed frame stops the invocation.
Keep earlier verified observations and use a fresh root for a new run.

### Screen image storage and verification

Give each observation its own directory keyed by the exact run, camera,
sequence, frame, exposure and pass. Coordinate epoch may repeat. The
caller resolves immutable configuration, observer, model, projection and
selection references. Include the chart, camera event and tetrad, sampling
and propagation policies, exposure, reconstruction, filter, detector
geometry and decision rule in those definitions. Never use node IDs,
attempt numbers or placement seeds as scientific keys. Supply observer
proper time only with a clock origin.

An example for a two-pixel standalone fixture follows. The reference
names denote definitions supplied by the caller.

~~~cpp
namespace im = screen_tiles::image;
im::Plan plan{};
auto& a = plan.image;
a.run = "demo";
a.camera = "left";
a.sequence = "pair";
a.exposure = "instant";
a.pass = "final";
a.frame = 7;
a.config = "flat-demo-v1";
a.observer = "static-origin-v1";
a.projection = "two-pixel-v1";
a.model = "scalar-demo-v1";
a.selection = "none";
a.length_unit = "M";
a.width = 2;
a.height = 1;
a.channels = {{"light", "model", "linear-v1", "scalar"}};
plan.generation = 9;
plan.attempt = 1;
plan.side = 2;
plan.nodes = 1;
plan.owners = {0};
im::begin("demo-left-7", plan);
im::PackWriter writer("demo-left-7", plan, 0);
writer.submit(9, 1, 0, {{0.1, 0.1}, {0., 0.25}, {-0., 3.}, {}, {1, 17}});
im::publish("demo-left-7", plan, {writer.finish()});
const auto observation = im::read("demo-left-7");
~~~

Use one writer per active node. Raster tile IDs increase across x first.
Supply one owner per clipped tile. The codec accepts any delivery order
and borrows a single tile until submit returns. Return that credit before
waiting for more tiles. Finish closes and verifies a pack. Publication
rechecks every pack and creates the authoritative `frame.h5` by exclusive
hard link. Require one filesystem, hard links, a trusted private directory
and immutable files. Abandon a failed attempt. Retry in a fresh subdirectory
with a new attempt number. Never repair, unlink or overwrite a winner.
Successful publication gives neither power-loss durability nor a physical
checkpoint.

Serialize HDF5 across the process, including file construction, destruction,
verification and callbacks. Use the same synchronization domain as other
serial HDF5 users. Release the queue lock before entering I/O. A separate
writer mutex cannot enforce this requirement.

### Image 2.0 manifest

Image 2.0 changes the root layout and pack identity. A 1.x-only reader
cannot interpret this layout. The native reader also accepts flat 1.0
and 1.1 publications, including hexadecimal and shorter paths. Use the
published manifest directly. No conversion is needed. Unknown versions
and mismatched packs fail verification.

The table maps flat fields to their new locations. Unmarked entries
are scalar attributes with their original names. Arrays are datasets.
Numbers use little-endian uint64 except for binary64 times and uint8
Choices. Strings are zero-padded ASCII in 256 bytes.

| Group | Attributes and datasets |
|---|---|
| Image | Width, Height, Frame, Sequence, Exposure, Pass |
| Camera | Camera becomes Name, Projection, Observer |
| Physics | Model, CoordinateTime, HasProperTime, optional ProperTime |
| Physics | ClockOrigin, LengthUnit, OmegaUnit |
| Sampling | Selection, VisibleKeys, ExteriorKeys, optional Choices array |
| Channels | Channels becomes Count, new Descriptors table |
| Storage | TileSide, Tiles, Nodes, Attempt, Owners and Packs arrays |
| Provenance | Run, Generation, Configuration, ImageMajor, ImageMinor |
| Provenance | ManifestChecksum, Legacy |

Configuration identifies a configuration. It does not specify units or
a physical time. Observer and Projection are references. Exposure is an
observation identifier. Legacy retains the diffuse provenance reference
and signals the Assessment payload. Empty Legacy denotes a generic image.
Choices retains the visible then exterior bits, least significant first
within each byte with zero padding. Omit it for zero keys.

Row i of Channels/Descriptors describes Means column i. Name, Role,
Space and Unit replace the corresponding numbered datasets. Background
and Component identify the source and member, replacing the provisional
1.1 Backgrounds list. A scalar uses Value. RGB uses Red, Green and Blue.
Direction encodes filtered linear sky colours, not Cartesian coordinates.
Generic images have empty Background and repeat Name in Component.
A future XYZ source can identify X, Y and Z explicitly once its space,
units and conversion are defined. Unknown diffuse groups are rejected.

The checksum uses the original FNV-1a 64-bit recurrence, starting at
14695981039346656037. XOR each byte and multiply by 1099511628211 modulo
2^64. Hash values in the following logical order, independent of HDF5
object creation order. Include all padding bytes. No paths, separators,
extra lengths or structure padding enter the digest.

~~~text
ImageMajor ImageMinor Width Height Frame Generation Attempt TileSide
Nodes CoordinateTime HasProperTime [ProperTime] Run Name Sequence
Exposure Pass Configuration Observer Projection Model Selection
LengthUnit ClockOrigin Legacy OmegaUnit Count Descriptors
VisibleKeys ExteriorKeys [Choices] Tiles Owners
~~~

Name here is Camera/Name. Hash descriptor rows in column order, with
six fields in order Name, Background, Component, Role, Space, Unit.
The resulting identity is the pack Identity. Continue the same digest
with Storage/Packs to obtain ManifestChecksum. The checksum excludes
itself. A pack receipt hashes Identity, Node and Rectangles, including
the tile checksums. Each tile hashes Omega, Unknown, Causes, Means and
then Assessment when present, in column buffer order. Flat readers
retain the original version-specific serialization.
These checks detect corruption without authenticating
an untrusted producer.

~~~py
import h5py

with h5py.File("images/front/frame-000000/frame.h5") as frame:
    print(dict(frame["Image"].attrs))
    for row in frame["Channels/Descriptors"]:
        print(*(value.decode("ascii") for value in row))
~~~

Read `Storage/Packs` as rows of four unsigned 64-bit integers giving
node, tile count, pixel count and
checksum. An empty node has zero counts and checksum. Each active file
has a `Rectangles` index with eight unsigned 64-bit integers per row.
The following h5py example inspects one tile. Use the native reader or
the independent Test_ScreenImage.py checks for integrity verification.

~~~py
from pathlib import Path

import h5py

manifest = Path("images/front/frame-000000/frame.h5")
root = manifest.parent
with h5py.File(manifest) as frame:
    attempt = int(frame["Storage"].attrs["Attempt"])
    channels = int(frame["Channels"].attrs["Count"])
    node = int(frame["Storage/Owners"][0])
path = root / f"attempt-{attempt}" / f"pack-{node}.h5"
with h5py.File(path) as pack:
    tile, x, y, w, h, offset, n, checksum = map(
        int, pack["Rectangles"][:8]
    )
    u = pack["Unknown"][offset : offset + n].reshape(h, w)
    means = pack["Means"][
        channels * offset : channels * (offset + n)
    ].reshape(h, w, channels)
    strict = u == 0.0
~~~

The visitor passed to `read` receives the whole tile rectangle, the
intersecting window in absolute coordinates and the borrowed columns.
Consume results provisionally until successful return. A quick crop
checks all indices and just the touching payloads. The default full
mode verifies every payload even when returning only a crop. The upper
crop edges clip to the visible raster. Pixel centers use x right, y down.
Omega is in sr. Unknown is a fraction of the original weight. Means
are linear, common-support model values with missing light omitted
from the numerator. Use `strict_mean` and `flux` to derive NaNs for
unknown weight above zero. Zero light alone never identifies a cause.

For Grouped import preserve its original descriptor and proof externally
at the referenced immutable location. Retain the eight diffuse channels
and four assessment fractions, mark coarse evidence with 512 and add
256 for unknown weight. Copy decision bits including exterior sites.
With no proof, use `unavailable` and zero key counts. Ordinary images
without selection use `none`. Neither case reconstructs a lens map,
sample history or restart state. Keep those products independently
versioned and linked to the exact observation.

### Charm++ screen writer

The `ScreenWriterService` integration uses the nonmigrating
`ScreenWriter` nodegroup from `ScreenService.ci`. It owns a verified
`image::PackWriter` for each active observation. ScreenTiles uses the
isolated service only for HDF5 output. Keep all other HDF5 clients out
of the process during this phase.
Use the registered `Unit.ParallelAlgorithms.ScreenWriter.Service` and
`Unit.ParallelAlgorithms.ScreenWriter.Observer` tests for solver-free
examples. The supported topology is one multicore Charm node in one
process. Tests use up to four PEs. Never checkpoint or migrate a live
service. Exit the phase only after terminal replies and quiescence.

Choose one synchronization mode before starting the service.

- In an isolated process pass `true` at construction. All instances
  share a process mutex. Exclude other HDF5 users.
- For coexistence, initialize ObserverWriter first. Bind its proxy once
  in Execute and pass `false`. Each entry resolves the local branch and
  calls `observers::Actions::GetLockPointer<observers::Tags::H5FileLock>`.
  Use the returned lock only in this entry. Hold it through complete
  synchronous codec calls including both verification passes, exceptions
  and handle destruction. Never acquire again in nested helpers. Release
  before sending. This covers ordinary observer actions taking that tag.
  Other clients require their own audit. HDF5 thread safety alone gives
  no such ordering. Lock waits and file access occupy a PE.

1. Set `writer::Limits` once. Choose 1–8 lanes, 1–64 producers per lane,
   1–producers slots and 0–producers pending requests per lane. Each lane
   has a byte ceiling of up to 141312 per slot (138 bytes times
   1024 pixels). Historical observations keep 131072 per slot. Open
   once per ticket with a fresh directory and capacity within that limit.
   Use strictly increasing (generation, attempt) per lane. The service
   keeps a high water mark even after a claimed attempt fails. Equal
   coordinate times are allowed. The service requires one owner. The
   separate receipt directory also verifies empty logical owners.
2. Wait for Ready. Reserve by ticket, node, producer and canonical tile.
   Allow one outstanding request per producer per observation. Each slot
   reserves room for the largest owned tile. An impossible capacity fails
   before file creation. FIFO waiters retain descriptors only. Pressure
   returns a refused descriptor to the controller. Retry it in order on
   a credit return. Never poll. Provision pending space for all other
   producers to avoid external retries.
3. Form owned pixel columns only after Grant. Submit once. The writer
   frees payload data before returning credit and promoting the next
   waiter. An Ack is provisional. The byte count covers logical columns.
   Budget separately for vector slack, serialization, metadata, HDF5
   caches and verification. Bound upstream traffic as well.
4. Finish after every acknowledgement. Echo the verified receipt for
   publication. The startup plan moves into the pack and back at seal,
   then into publication. A fresh manifest decode and second full pack
   scan precede exclusive hard link creation.
5. Cancel abandoned work before publication. Failure revokes all grants
   and waiters for the ticket after in-flight writes drain. Ignore late
   replies for revoked tickets. Once publishing starts, await the result.
   Drain producers and callbacks before lane reuse. Check for a valid
   winner before retrying in a new attempt. Retain failures for inspection.
   The timed test exercises a delayed producer, without process loss.

The maximum visible decision count in Image 2.0 remains 134,217,728
bits. Exterior capacity remains 67,108,864 bits. The byte stream is
unchanged. Older readers reject visible counts above 67,108,864.
For the C8 margin layout at 4096 × 3072, the visible count is
100,663,296 and the two-cell border adds 229,504 addresses. The
12,611,600 proof bytes appear once in the manifest and travel only at
startup. Concatenate visible and exterior bits before rounding up to
bytes. Keep unused high bits zero. Exterior addresses include reserved
sites independently of eligibility. An explicit mask records decisions,
without implying that the chosen filter or physical solver ran.

### Experimental Camera A stellar still

Build with Boost 1.90 or newer. Use the complete
`tests/InputFiles/RayTracing/ScreenStars.yaml` deck. Replace its absolute
path and supply the two external SHA-256 pins for the same v2.1 release.
Keep the explicit `TreeFormat` and `Storage` in each `StarCatalog`.

Synthetic rendering requires one explicit reconstruction and its matching
PSF. The scientific control uses these entries inside `StarCatalog`.

```yaml
Reconstruction: Triangulated
PSF: {GaussianFwhm: 1.5, Radius: 4, Center: Floor, Renormalize: false}
```

For the experimental receiving-beam calculation use both entries below.

```yaml
Reconstruction: HybridBeam
PSF:
  GaussianSigma: 0.6
  Radius: 2
  Boundary: Closed
  Normalization: UnitPhaseMean
```

Both paths discover images on the same corrected C8 triangles. The
`Settings::discover` callback sees the unscaled source and owned seed.
The image observer and adjacent, clipped and tail totals apply only to
Triangulated. HybridBeam requires a primary provider indexed by native
pixel. Its optional observer reports each accepted source, cell, pixel,
inverse offset, angular magnification, weight and seed residual.

For a receiving pixel let L be the length of the camera ray
(x + 0.5 − W/2, f, H/2 − y − 0.5). Project right and down onto the launch
axes and divide by L. Apply the stored sky columns to get the two columns
of D in radians per pixel. Invert the gnomonic displacement in this
tangent plane. Use μ = f / (L³ |det D|) and multiply attenuated XYZ once
by μ and the Gaussian density truncated to a closed disk of radius two.
The normalization is the inverse integral over that disk. Individual
lattice phases can have a different total.

A candidate within 2.25 pixels must agree in parity and within 0.25 pixel
of the seed. Purchased vertices of the owning cell must also agree.
Multiple viable seeds for the same source at one pixel are unresolved.
HybridBeam orders provisional pairs by pixel, unsigned source and cell
in runs of up to 65536. It withholds a conflicting pixel/source group
even if the conflict arrives in a later run. Resident KD queries order
tree offsets by unsigned source in runs of up to 100000. Both use
private temporary files only on overflow. Allow two files of up to
512 MiB each for pairs and two of up to 80 MB per simultaneous visitor
on the system temporary filesystem. Use disk-backed space. A scratch
error or exceeded file budget fails the frame. Callbacks are provisional
until successful return. EllipticalBeam deposits ordered hits directly.
The HYBRID_COUNTS line lists deposits,
missing, captured, bad frame, conditioning, chart, parity, residual,
witness and conflict counts. Support uses the existing missing, capture,
singular and numerical bits. Strict export excludes these pixels even
when other valid light survives. A clear mask cannot certify fold recall.
`Buffered` is unsupported here. Changing `Rendering.PredictedLightStorage`
between `Retain` and `Regenerate` changes when the controller evaluates
predictions. This is independent of `Parallelization.StencilPolicy`.

For direct discovery use
`tests/InputFiles/RayTracing/ScreenEllipticalBeam.yaml`. Supply the
absolute descriptor path and matching external pins. The entries are

```yaml
Reconstruction: EllipticalBeam
PSF:
  GaussianSigma: 0.6
  Radius: 2
  Boundary: Closed
  Normalization: UnitPhaseMean
```

Call `stellar::render_elliptical(sky, settings, receiver, 100000)` with
a resident Spatial handle's referent and the same primary callback as
HybridBeam. Leave the discovery, hybrid and exterior settings unset.
Use the native ID to supply sky direction, launch, oriented launch axes
and two sky derivatives per launch radian. No site or cell is required.
The controller still completes C8 scheduling, corrections and the choices
plane. No solver work is saved.

Each pixel searches independently. For a unit centre n and rotated star d
require z=n·d positive. The displacement d/z−n avoids pole and wrap seams.
The closed disk in inverse coordinates projects to semiaxes twice the
singular values of D. Cartesian split tests use its projected coordinate
extents plus a bound on radial curvature. Ambiguous bounds scan all rows.
Pass the final cap control flag for a conservative chord search instead.
Both use the same exact inverse and density above.

ELLIPTICAL_COUNTS uses the same counter order. A failed centre or derivative
flags support. Capacity or nonfinite flux errors abort the frame.
Pair callbacks are in native pixel and unsigned ID order. Cell, seed
residual and interior membership are unused. No triangle checks apply.
The native reconstruction label is EllipticalBeam. Image and spill counts
stay zero because this algorithm counts pixel contributions only. A star
may contribute to many pixels. Each pixel has just one local inverse and
can miss multiple branches within its footprint.

Use Resident storage for all three entries.

* For sky/manifest.json use InMemoryKDTree with ManifestSHA256 and
  PayloadSHA256.
* For indexed-sky/SyntheticSky.yaml use PersistentKDTree with both
  source pins and DescriptorSHA256.
* For GaiaD1/LMC.yaml or GaiaD1/AllSky.yaml use PersistentKDTree with
  InventorySHA256 from the external release receipt.

For a prepared synthetic sky, run the native build target from any
working directory with absolute paths and independently obtained pins.

```sh
"$build/bin/StarSyntheticIndex" build "$root/sky/manifest.json" \
  "$root/indexed-sky" "$manifest_sha" "$payload_sha" > receipt
pin=$(awk '/^DescriptorSHA256 /{print $2}' receipt)
"$build/bin/StarSyntheticIndex" verify "$root/indexed-sky/SyntheticSky.yaml" \
  "$pin" "$manifest_sha" "$payload_sha"
```

Keep the receipt separately. Change File to the absolute descriptor
path, set TreeFormat to PersistentKDTree and add DescriptorSHA256
from that receipt. The source directory stays sealed. Move both sibling
directories together without symlinks. A fresh build needs a new output
directory on a filesystem supporting hard links. After interruption
choose a fresh name. Verification never repairs a product.

SKD1INS1 binds the v2.1 inertial rotation and binary64 projection.
After the eight magic bytes come little-endian uint32 row and leaf
counts, two 64-byte ASCII source digests, then one little-endian uint32
source ordinal per position. The pinned canonical descriptor authenticates
the entire file. Each range longer than 16 splits around its middle
element, cycling x, y, z. The reader checks coverage, applies permutation
cycles and verifies ancestor bounds against locally decoded vectors.
Pruning includes the allowed 1e-13 split tolerance. Camera A rotates
only queried vectors. Other releases and coordinate versions fail closed.

The one-process controller admits one or two workers, opens the verified
catalogue before granting work, and owns it until publication. The
experimental still has no migration, checkpoint, deadline or restart
support. Use 1664 MiB of managed renderer memory and allow independent
headroom for runtime, libraries and OS. The controller joins 2304 centers
and 975 corrections using native keys. The 32 by 32 crop retains the
3840 by 2160 perspective. All incident cells contribute in one pass.
Image 3.1 carries integrated relative XYZ and local support separately.
Use `spectre render-image frame.h5 --channel stars --strict --output stars.png`
or select `support`. A clear crop may still miss folds and windings.
Synthetic colour is approximate, with extinction already applied and
frequency ratio fixed to unity.

For whole-sensor **planning only**, use
`tests/InputFiles/RayTracing/ScreenFullSensor.yaml`. Run
`ScreenTiles +p1 --input-file ScreenFullSensor.yaml --check-options` with
the path to that file. Keep `Task: Validate`, `NativeWindow: FullSensor`
and `ContextPixels: 2`. Set `Camera.Resolution` to the actual sensor,
for example `[256, 144]`, `[1024, 576]` or `[3840, 2160]`. Keep the explicit
method and matching PSF, catalogue format, storage, orientation and pins.
The absolute file name is a placeholder. FullSensor validates the
configuration and counts without opening the sky or verifying file contents.
It rejects Render until parallel reconstruction and publication are ready.
The existing renderer memory check cannot certify a full-frame allocation.

`screen_tiles::stars::SamplePlan` uses global detector edges with x right
and y down. Pixel (i,j) has center (i+0.5,j+0.5). Add half a pixel once
to each PerspectiveFilter sample coordinate. Square pixels at horizontal
60 degrees give focal length W sqrt(3)/2 in pixels. Both dimensions must
be positive and at most 2^21−2, the aspect must resolve in PerspectiveFilter,
and the padded sensor must fit 2^26 cells. The only crop remains
`NativeWindow: [3734, 2054, 3766, 2086]` with `ContextPixels: 8` at 4K.

Whole-sensor centers and C8 donors include the two-cell camera margin.
The single global budget is floor(E/10), where E counts C8 positions
within a closed two-pixel radius of any visible pixel center, including
exterior positions. Invalid samples keep their keys. Additional neighbor
requests can borrow existing samples without changing this budget. The
camera margin guarantees neither triangle connectivity nor complete PSF
support. P1 keeps its original stamp rows and crop-based eligibility.

For D1 only, set Task to Validate. Keep the same outer deck and replace
the entire StarCatalog mapping with File, TreeFormat, Storage and
InventorySHA256. Set RendererMemoryLimitMiB to 6144. The native
`TestStellarCatalog --check DECK` checks options and the pinned descriptor
and checksum list. `--open` also streams the inventory and materializes the
native KD, observations, D1 records and a single response asset. AllSky
owns one Original and one Exterior handle. Queries are ICRS degrees with
separate unresolved membership. No Gaia photometry or rendering is enabled.

Retain MIT, synthetic model and colour data notices. Gaia use requires
the applicable ESA/Gaia/DPAC acknowledgments and upstream model and
passband terms. Follow LICENSE.txt and docs/PublicationPolicy.md and
cite SpECTRE for publications using this work.
