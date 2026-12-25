// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <optional>
#include <vector>

#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/Timelike.hpp"

namespace ray_tracing {
/// One unmodified transported tetrad and the outcome of explicit conversion.
/// Rates contain three blocks (b, s_i) differentiated in coordinate time.
/// The optional event is absent if this sample failed the selected policy.
struct TransportFrame {
  ObserverState raw{};
  std::array<double, 12> rates{};
  double normalization{};
  double orthogonality{};
  double spatial_error{};
  double gram_ratio{};
  bool right_handed{};
  bool raw_valid{};
  std::optional<ObserverState> event{};
  double velocity_change{};
  double axis_change{};
  /// Multiply raw W by this factor and add its logarithm to L for the event.
  double energy_scale = 1.;
};

/// Kinematics and frames in the same increasing epoch order. The orbit
/// always describes the raw solution, including when restoration was requested.
struct TransportResult {
  TimelikeResult orbit{};
  std::vector<TransportFrame> frames{};
  /// Copy all validated events or throw, identifying a failed frame.
  std::vector<ObserverState> observers() const;
};

/// Parallel transport of a validated observer along its freely falling orbit.
/// If restore is true, apply bounded symmetric orthonormalization at output
/// only. Check orbit.status first, then observers() for camera acceptance.
TransportResult transport_observer(
    gsl::not_null<BackgroundSpacetime*> background,
    const ObserverState& initial, const std::vector<double>& epochs,
    double proper_time = 0., const TimelikeOptions& options = {},
    bool restore = false);
}  // namespace ray_tracing
