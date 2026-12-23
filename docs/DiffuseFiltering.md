\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond
# Shared diffuse filtering on a fixed screen

The opt-in host API is in
`ParallelAlgorithms/RayTracer/DiffuseSession.hpp`. It uses the existing
[reconstruction](BeamReconstruction.md) and [session](TraceSession.md).
No renderer defaults change. A caller supplies the mesh and nodes, owns
the Kokkos lifetime for live calls and partitions source rows and output
tiles. Replay needs only the filtering library and saved rows.

## From a model to a pixel

For a 4096 by 3072 calibrated perspective model, let `primary` be the
matching ordinary TraceSession. Incorporate the mesh revision and actual
vertex backend in the model scene string. For a demonstration, the first
two rows of destinations need the first four source rows. Omit live
resolution to inspect incomplete results.

```cpp
using namespace ray_tracing::screen;
const auto& g = model.mesh().geometry();
DirectionId id{{g.width, g.height, g.panorama, g.focal}, g.scene,
               primary.ray_key(), "", false};
auto rows = reconstruct_c8(model, id, 0, 4);
auto requests = pending_c8(rows);
auto resolved = resolve_c8(std::move(rows), primary, false);
auto saved = resolved.pack();
auto restored = DirectionBlock::unpack(id, 0, saved);
auto light = shade(restored, diffuse_skies);
const LightBlock* window[] = {&light};
auto pixels = gather(id, {0, 0, g.width, 2}, window);
```

For the calibrated panorama use the polar session's ray key in place of
the empty string. Resolve first with the original camera and then pass the
returned block to the polar session with rolled set to true. Each call
consumes unresolved samples for its own branch. A failed answer stays
unknown. Explicitly decide whether to retry it. Each ordinary dispatch
costs a physical integration. A pending queue contains only unknown rows
on covered faces and its scatter addresses that subset. The sample key
locates the record in the full block. Uncovered holes stay unknown.

The corresponding Python example assumes a model with the same scene ID
and focal length, and initialized sessions. The last argument to
DirectionId marks synthetic data.

```python
import numpy as np
import spectre.RayTracer as rt

grid = rt.C8(4096, 3072, False, 0.5 / np.tan(np.pi / 3))
identity = rt.DirectionId(grid, scene, primary.ray_key, "", False)
block = rt.reconstruct_c8(model, identity, 0, 4, threads=1)
block = rt.resolve_c8(block, primary, False)
payload = block.pack()
light = rt.DirectionBlock.unpack(identity, 0, payload).shade(1)
result = identity.gather([0, 0, 4096, 2], [light])
intensity = result["intensity"].reshape(2, 4096, 8)
```

For offline inputs the DirectionBlock constructor copies contiguous
owner (uintp), frozen decision (int32), final origin (uint8) and direction
(float64, N by 3) arrays. Verify external receipts against the exact
session, parent and residual offsets before assigning direct origins.
Only a successful trusted crossing supplies sky. Ambiguous, grazing,
pole-degenerate, failed and time-limited outcomes remain unknown.
Only captured rays and approved dark faces contribute known zero.
A reconstructed sky direction carries no inversion or parity guarantee.

## Shared cells and camera convention

Rows increase down and columns right. A global key is eight times the
row-major source cell plus a slot from zero to seven. The net is the
first eight scrambled two-dimensional 32-bit Sobol pairs from seed
7562000. For each dimension XOR the word with the high 32 bits of
SplitMix64 on 0x470010000c000000 plus 2^39 plus twice the global cell
index plus the dimension. Scale by 2^-32 and add the integer cell corner.
Only replicate zero is implemented. At most 2^24 cells fit below the
replicate field. Neither halos nor tile changes restart the sequence.

The seed is a fixed stream identifier inherited from the camera G
experiment. Its original dimensions do not size the current grid.
The historical counter added the replicate number times 2^25. Some
of those bits are already set in the seed, so this was addition with
carries. Only the low 25 counter bits vary in this implementation.
The cell count limit keeps them within one replicate. For the same
linear cell, changing the projection or resolution reuses the same
fractional sequence. A key alone cannot identify a physical ray.
Keep the grid and scene identity with it. A new scrambling seed or
replicate would require a distinct sampling version for cache reuse.

Use C8::positions or grid.positions(first, count, threads) for any
contiguous key range. C8::position also supports individual keys.
LaunchEncoder::encode and identity.encode(keys, threads) preserve input
order, including repeats. The key doubles as the sample ID. Python returns
the parent, two residual offsets and roll flag per supplied uint64 key.
Use the corresponding identity's ordinary session for each flag.

The exact encoder is specific to the two calibrated grids. Perspective G
uses a 120 degree horizontal field, the 45 degree rotated frame and the
128 by 96 camera. E uses a full 4096 by 2048 sphere with a 256 by 128
camera. Its longitude increases right from the center and latitude
increases up. When absolute observer z exceeds 0.96 use the camera with
up vector (0,1,0). The matrices in SharedSampling.cpp are binary64
inner products of the original observer tetrad with the launch tetrad.
The unrolled E matrix is identity. Preserve the fused dot products,
perspective normalization, angular round trip and nearest-even parent
split. Parent indices alone are clipped. The residual retains the
unsnapped launch. Use default IEEE round-to-nearest arithmetic.
For other projections supply a separately validated encoder. The general
centered ScreenSession adapter remains available for compatible cameras.

## Storage and gathering

A block owns whole rows. Element i has key 8 times width times first row
plus i. Retain one block per source range. For a destination rectangle
(x,y,width,height) load the intersecting full rows plus two rows above
and below, clipped to the raster. Keep overlapping LightBlocks and discard
expired rows. Arbitrary tile order is supported. Reject overlapping or
absent required rows. Encode missing samples explicitly as unknown.
Outputs are row-major, independently owned and valid after window reuse.

Pack returns binary bytes. Persist the bytes together with the expected
DirectionId, row range and an external strong file digest. Unpack compares
the expected header and first row and checks length, internal checksum,
origin consistency and unit sky directions. The header records C8 version,
CT screen and encoder versions, binary64 byte order, projection, boundary
rules, dimensions, focal length, scene and ordinary session identities.
Each record stores owner, decision, origin and three direction components
in 34 bytes. This is a same-endian replay format. A checksum detects
accidental damage. Input authenticity and truthful backend and synthetic
labels remain the caller's responsibility. Keep synthetic and physical
stores separate. Use the same ordered mesh and node digest for replays.
Reject a changed mesh, camera, roll, solver or sampling identity. New
skies and exposure do not require propagation. Recompute memberships
for a changed filter using compatible directions.

The gather loops over five rows and five cells in local increasing
order, then slots. Clip G at every edge. E uses nearest horizontal
periodic separation once per cell and clips vertically. Use exp(-r²)
for r² at most four and zero outside, with no 1/8 factor. Z includes
unknown and captured contributions. Fractions are ordered dark,
reconstructed sky, direct sky, direct capture, unknown. Multiply the
last fraction by Z for unknown weight. Any positive unknown weight
makes every intensity and flux NaN. Handle that mask before display.
Flux equals intensity times the center solid angle. With offsets u,v
from the center in image widths and focal length f, the perspective
factor is f divided by W² times (u²+v²+f²) to the power 3/2 in the
denominator. On the panorama use 2π² cos(latitude)/(W H).
Optional audit mode fingerprints ordered keys and weight bits per pixel.

## Example sky provider

The native shade function accepts a thread-safe, nonthrowing function
from a unit vector to eight linear channels. Python exposes the bundled
provider. Each sky row is evaluated once per retained window. With
(x,y,z) the unit source direction, the channels are white 1, RGB
0.5 + 0.4 (x,y,z), a checker and three bands. The checker is one for an
even sum of floored signed longitude and latitude in degrees. Use
atan2(y,x) and atan2(z,hypot(x,y)), including the floating-point pole
and branch-cut conventions. Phase is the first uniform draw on [0,2π)
from NumPy default_rng seed 753404.

```text
phase = 0.8967647579746446
c = .5 + .5 sin(7x + 4y - 5z + phase + 1.5 sin(13y + 7z))
f = exp(-14 sin²(2500z + 1650x + 33 sin(29x - 16y) + phase))
p = .5 + .5 sin(840y - 550x + 25 cos(22z + 9y))
bands = (.025 + .61c² + .33f, .045 + .37p + .45fc,
         .12 + .48(1-c) + .30f + .085p)
```

Display finite linear intensities after exposure, clipping to [0,1],
square root, multiplication by 255 and nearest-even rounding. Replicate
the grayscale channels for RGB. Use transparent alpha for missing data.
Future mesh builders supply new immutable snapshots and distinct IDs.
Streaming clients own scheduling, persistence, verification and retries.
