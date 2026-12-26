// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"

namespace ray_tracing {

/// Owning, aligned ordinary results. Only crossed rows have crossing data.
/// Check ambiguous and grazing separately before trusting a crossing.
struct RayBatch {
  /// Owned launch identities and offsets in submission order.
  std::vector<BeamSample> samples{};
  /// One ordinary result per sample, including failed centers.
  std::vector<ReferenceRay> rays{};
};

/*!
 * \brief Reuse a single initialized background and camera for host batches.
 *
 * Construct after Kokkos initialization. Destroy the session and all BeamTables
 * before finalization. Construction clones the background once and copies the
 * camera. Changing any scene setting requires a new session. The caller owns
 * the runtime. Use from its host control thread. Calls serialize per session.
 * No result aliases session scratch, which grows to the largest batch of each
 * kind. No trajectory history or persistent cache is maintained.
 *
 * Supply explicit sample IDs, unique together with the parent ray index within
 * each call. Repeated physical positions with different IDs are allowed. The
 * parent must be in range and offsets finite, but offsets may leave the pixel.
 * Invalid batches throw before integration. Empty batches are allowed. Rows
 * follow input order. The caller partitions samples and joins by ID.
 *
 * Use the result-specific key plus the parent and exact offsets for physical
 * reuse, only when beam_cache_reusable(metadata()) holds. Session keys are
 * independent of the legacy beam table format. Only analytic backgrounds have
 * been qualified.
 */
class TraceSession {
 public:
  /// Clone the background and initialize the copied camera for one frame.
  TraceSession(const BackgroundSpacetime& background, Camera camera,
               size_t frame, const TraceOptions& options,
               const LightBeamOptions& beam_options);

  /// Return owned ordinary results. Submit sequentially on the host.
  BeamMetadata event_metadata(const EventPolicy& policy) const;
  EventBatch trace_events(const EventRequest& request, size_t rank = 0,
                          size_t ranks = 1);

  RayBatch trace_rays(const std::vector<BeamSample>& samples);
  /// Return a new host table. Check beam validity before using derivatives.
  BeamTable trace_beams(const std::vector<BeamSample>& samples);

  /// Supplied frames have no calibrated screen convention.
  bool has_supplied_observer() const { return camera_.has_supplied_observer(); }

  /// Beam metadata extended with Kerr boost components when applicable.
  const BeamMetadata& metadata() const { return metadata_; }
  /// Configuration key for ordinary propagation, excluding sample offsets.
  std::string ray_key() const;
  /// Configuration key including stencil settings, excluding sample offsets.
  std::string beam_key() const;

  /// Retained launch-state capacity for ordinary and tangent batches.
  std::array<size_t, 2> capacities();

 private:
  void validate(const std::vector<BeamSample>& samples);
  std::unique_ptr<BackgroundSpacetime> background_;
  Camera camera_;
  size_t frame_;
  TraceOptions options_;
  LightBeamOptions beam_options_;
  BeamMetadata metadata_{};
  std::mutex mutex_{};
  std::vector<std::pair<size_t, size_t>> keys_{};
  std::vector<RayTracer_detail::Vars> ray_states_{};
  std::vector<RayTracer_detail::BeamVars> beam_states_{};
  std::vector<std::array<double, 2>> pixels_{};
  std::vector<size_t> ids_{};
  std::vector<LightBeam> beams_{};
};
}  // namespace ray_tracing
