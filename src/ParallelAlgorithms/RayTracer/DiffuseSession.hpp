// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"

namespace ray_tracing::screen {
/// Construct canonical full source rows. Deferred samples remain unknown.
DirectionBlock reconstruct_c8(const Reconstruction& model,
                              const DirectionId& id, size_t first_row,
                              size_t count, int threads = 1);
/// Select only unresolved supported samples. Uncovered holes stay unknown.
Queue pending_c8(const DirectionBlock& block);
/// Resolve a single calibrated camera branch. Other samples are preserved.
/// The caller supplies the exact session keys in DirectionId.
DirectionBlock resolve_c8(DirectionBlock block, TraceSession& session,
                          bool rolled);
}  // namespace ray_tracing::screen
