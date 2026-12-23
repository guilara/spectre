// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once
#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
namespace ray_tracing::screen {
/// Accept a complete, uniquely ID'd beam batch in arbitrary order.
Nodes session_nodes(const ScreenMesh& mesh, const TraceSession& session,
                    const BeamTable& beams, const std::string& beam_key);
/// Centered camera mapping. Sample IDs are persistent vertex IDs or caller
/// keys.
BeamSample camera_sample(const Geometry& geometry, const TraceSession& session,
                         Point pixel, uint64_t key);
/// Result of resolving a deferred sample.
struct Answer {
  /// Outcome of the center, initially unknown.
  Visibility visibility = Visibility::Unknown;
  /// Unit source vector only for sky visibility.
  Vector direction{};
};
/// Trace deferred samples once and scatter. Preserve preexisting results
/// elsewhere.
std::vector<Answer> resolve(const Geometry& geometry, TraceSession& session,
                            const Queue& queue, std::vector<Answer> answers,
                            const std::vector<BeamSample>& encoded = {});
}  // namespace ray_tracing::screen
