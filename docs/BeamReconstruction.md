\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond
# Fixed screen reconstruction

The opt-in host API in `ray_tracing::screen` takes an oriented triangular
mesh, beam data and continuous sample positions. Link `RayTracer` with
Kokkos enabled. Construction and interpolation need no interpreter or
propagation. For live acquisition, initialize Kokkos once and use the
[session guide](TraceSession.md).

## Native use

This example takes a mesh in the session's rest frame. Each vertex has a
persistent ID. In production, retain the model across batches and merge
overlapping input chunks by key before submitting any ordinary requests.

```cpp
#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"

std::vector<ray_tracing::screen::Answer> reconstruct(
    ray_tracing::TraceSession& session, ray_tracing::screen::ScreenMesh mesh,
    const std::vector<ray_tracing::screen::Point>& pixels,
    const std::vector<uint64_t>& keys) {
  using namespace ray_tracing::screen;
  const auto g = mesh.geometry();
  std::vector<ray_tracing::BeamSample> samples;
  for (const auto& site : mesh.sites()) {
    samples.push_back(camera_sample(g, session, g.pixel(site.q), site.id));
  }
  const auto beams = session.trace_beams(samples);
  const auto nodes = session_nodes(mesh, session, beams, session.beam_key());
  const Reconstruction model(std::move(mesh), nodes);
  const auto locations = model.locate(pixels);
  std::vector<Answer> answers;
  std::vector<Decision> decisions;
  for (const auto& loc : locations) {
    const auto result = model.predict(loc);
    decisions.push_back(result.decision);
    answers.push_back({result.value.valid ? Visibility::Sky
                       : result.decision == Decision::Capture
                           ? Visibility::Captured
                           : Visibility::Unknown,
                       result.value.direction});
  }
  return resolve(g, session, fallback(g.scene, keys, pixels, decisions),
                 std::move(answers));
}
```

Use `Geometry{false, width, height, focal, session.beam_key()}` for a
perspective plane. Set focal to one half divided by the tangent of half
the horizontal opening angle. Vertical opening must be consistent with
the aspect ratio. Use `Geometry{true, width, width/2, 0., session.beam_key()}`
for a 360 by 180 degree panorama. The session adapter supports centered
camera pixels. It checks the metadata, projection and supplied batch key.
Keep each batch's original beam key alongside its table, including after
reordering. External nodes must have their own provenance and be ordered
like the mesh sites. The public tangent backend is a numerical stencil.

## Coordinate contract

* Positions start at the top left corner. Pixel centers have half-integer
  coordinates. Increasing coordinates go right and down. Only panorama
  longitude wraps. Exact panorama poles have no pixel query result.
  `locate_ray` also supports unit bearing queries for cube topology.
* Site vectors use right, forward, up in the observer frame. Perspective
  sites are Q times (horizontal slope, 1, negative downward slope), with
  Q = 2^22. Their chart is 6. The optional `dyadic_pixels` flag certifies
  vertices on the 1/8192 output-pixel lattice, allowing round-trip error
  below 1e-9 pixel. Query positions never undergo this conversion.
* A sphere site has integer components in [-Q,Q], with maximum absolute
  component Q. Chart 2a has positive normal along axis a, chart 2a+1 has
  negative normal. The axes are the next two cyclic axes, the second
  multiplied by the normal sign. Divide transverse components by the
  absolute normal component. Share a physical ID across chart transitions.
  Do not duplicate the site. Triangles use the three site IDs in positive
  chart winding followed by the chart number. Panorama meshes must close.
* For node direction n, angular derivative S and two launch axes B in rows,
  the fitting derivative is S B times the derivative of the normalized
  chart ray. Invalid columns are represented by a false validity flag and
  finite placeholder zeros. Sky visibility may survive a derivative failure.
* `Differential` stores columns as three-vectors. The first angular basis
  vector is the normalized cross of the view ray with its least-aligned
  coordinate axis, breaking ties in x,y,z order. The second is the ray
  crossed with the first. Pixel columns are S A for the local camera map A
  per output pixel. The angular determinant is n dotted with the cross of
  the two angular columns. The pixel determinant also includes det A.
  Singular values are angular. A ratio below 1e-8 warns of poor conditioning.
  Inversion, parity and stellar magnification remain unqualified.

## Python

With `rt` denoting `spectre.RayTracer`, pass C-contiguous arrays. All
coordinates and node fields use float64, IDs and face indices use uintp,
and sample keys use uint64. Build the arrays from site-ordered rows.

```python
nodes = np.ascontiguousarray(np.column_stack([
    visibility, valid, direction, S.reshape(-1, 6), B.reshape(-1, 6)
]), dtype=np.float64)
model = rt.BeamReconstruction(
    scene, panorama, width, height, focal, ids, sites, faces, nodes,
    bins=64, dyadic=False, threads=1,
)
out = model.query(pixels, keys, derivatives=True)
deferred = out["fallback_rows"]
queue_keys, queue_pixels = keys[deferred], pixels[deferred]
```

The shapes are (N,), (N,3), (F,4) and (N,17) for ids, sites, faces and
nodes. Node columns hold visibility (-1 unknown, 0 captured, 1 sky), a 0/1
validity flag, n, row-major S (3 by 2) and row-major B (2 by 3).
Queries use (M,2) positions and (M,) keys. `owner` is a face row, with
the canonical persistent triple obtained by sorting that row's IDs.
`chart`, `local`, `count` and `child` describe location. An absent index
is the maximum uintp. Perspective local coordinates use output pixels.
Direction is NaN off accepted sky. Optional `jet` holds row-major S,
row-major pixel derivative, angular determinant and ascending singular
values. Set `hermite=True` to evaluate H on the same accepted faces.
`diagnostics()` columns are H availability, CT availability, mixed, dark,
invalid neighbor, travel, limit, eta, unit-width score, eligible, native
support and diffuse mask. Native support and mask use 1 sky, 0 dark,
-1 unavailable or withheld respectively.

## Diffuse screen v1 and ownership

H uses cubic endpoint jets and the mean quadratic edge control at the
center. CT splits at the centroid. For each directed outer edge the left
unit normal is (-dy,dx) divided by edge length. Its midpoint derivative
is the average of endpoint derivatives on that normal. The inner controls
solve the cubic C1 constraints. Across cube charts the normal estimates
are local and can differ. No seam correction is applied.

Both fits require valid nodes, positive pairwise source dot products and
positive hemisphere margins above 1e-8 for their controls. Evaluate at
edge midpoints, centroid and permutations of (0.6,0.2,0.2). Transport CT
columns to H along the short arc when 1 + dot exceeds 1e-10. Eta is a
quarter of fmax of the maximum angular discrepancy and the maximum
transported gradient norm times the square root of solid angle. An invalid
transport poisons that gradient maximum. A single finite maximum survives
fmax. Limit is the minimum square root of unit-width pixel solid angle at
vertices, midpoints and centroid. Score is eta / max(limit,1e-14).

Require both fits, unmixed sky, supported edge neighbors, maximum endpoint
travel below pi, limit above 1e-10, eta above 2.5e-15 and width times score
strictly below 0.1. Travel is edge angular length times the norm of the
endpoint derivative along the unit great-circle tangent, maximized over
both endpoints of all edges. A dark face and all existing edge neighbors
must be entirely captured for confident capture. Open edges introduce
no additional neighbor. Ties choose the smallest sorted site triple
regardless of status. Disagreement on native support or mask vetoes use.

Decisions are 1 approved, 0 confident capture, -1 withheld, -2 missing,
-3 conflict and -4 outside or unsupported. Only the middle three negative
codes request ordinary traces. A hole stays outside. Unique requests follow
first occurrence. `scatter` maps duplicates to the request row and resolved
positions to the absent sentinel. Reusing a key for different coordinates
or decisions is an error. Merge globally using the same rule across chunks.

Centered conversion uses output coordinate times camera resolution divided
by output resolution, minus 0.5. Split into a legal parent and a residual.
The canonical key becomes the sample ID. For exact reuse of an existing
same-camera encoding, pass the original BeamSample vector in request order
to `resolve`. Verify provenance and exact offsets before cache reuse.
Rotated camera batches require their own frame mapping and session.
Ordinary results have no derivative. Only physical capture represents
zero sky light. Failures remain unknown.

Construction copies or takes ownership of the inputs. Models have no
query caches or shared scratch. Use locations with their originating model.
Batch calls allocate caller-owned outputs and temporary storage proportional
to the batch. Use a bounded thread count and avoid nested parallelism.
P7A.5g.5 supplies sampling, filter membership and cross-tile merging.
A topology change requires a new model. Incremental refinement remains
outside this interface.
