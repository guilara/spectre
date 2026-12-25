// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <pup.h>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

/// An owning discrete prescription. Indices are zero-based in the original
/// sequence, independently of the order in which frames are requested.
class CameraSequence {
 public:
  /// For deserialization only.
  CameraSequence() = default;
  /// Check the timeline and common settings without loading a background.
  CameraSequence(std::vector<ObserverState> states, CameraProjection projection,
                 std::array<size_t, 2> resolution, bool center_rays,
                 double integration_time, bool only_upper_half = false);

  /// Number of events.
  size_t size() const { return states_.size(); }
  /// Return a copy of the prescribed data, before metric validation.
  ObserverState state(size_t frame) const;
  /// Return an independent camera bound to this global frame. Initialize it
  /// in the local background, or pass it to a tracing API with the same index.
  Camera resolve(size_t frame) const;
  /// Serialize only the prescription and validate it on receipt.
  void pup(PUP::er& p);

 private:
  void validate() const;
  std::vector<ObserverState> states_{};
  CameraProjection projection_{};
  std::array<size_t, 2> resolution_{};
  bool center_rays_{false};
  double integration_time_{};
  bool only_upper_half_{false};
};

/// Owned ordinary results in global ray order within a rank partition.
struct SequenceFrame {
  /// Global index.
  size_t frame;
  /// Observer coordinate time.
  double epoch;
  /// Global ray index of the first local row.
  size_t first_ray;
  /// Terminal states.
  RayResults results;
  /// Termination reasons.
  RayStatuses statuses;
  /// Optional history in backward propagation order.
  std::optional<RayTraces> history;
};

/// Trace all events or a selection in request order. Use a fresh HDF5 file
/// per rank. A later metric failure leaves previously written frames intact.
std::vector<SequenceFrame> trace_sequence(
    gsl::not_null<BackgroundSpacetime*> background,
    const CameraSequence& sequence,
    const std::optional<std::vector<size_t>>& frames = std::nullopt,
    size_t rank = 0, size_t num_ranks = 1, const TraceOptions& options = {},
    const std::optional<std::string>& output_file_name = std::nullopt);

}  // namespace ray_tracing
