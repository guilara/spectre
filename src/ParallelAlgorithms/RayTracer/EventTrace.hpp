// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/PhotonEvents.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"

namespace ray_tracing {
enum class EventMethod { Ray = 0, Tangent = 1, Fan = 2 };
enum class SourceAssessment {
  Crossing = 0,
  ModelAbsent = 1,
  NumericalMiss = 2,
  Incomplete = 3
};
SourceAssessment assess_source(const PhotonResult& result);
enum class DerivativeReason {
  Valid = 0,
  NotRequested = 1,
  Pole = 2,
  Missing = 3,
  Grazing = 4,
  Boundary = 5,
  SideFailure = 6,
  ReadoutFailure = 7,
  IllConditioned = 8,
  Mixed = 9,
  NotSmooth = 10,
  Ambiguous = 11
};

/// Remaining settings (including the energy threshold) come from the scene.
/// Limits apply independently per member, including a possible center restart.
struct EventPolicy {
  EventMethod method = EventMethod::Ray;
  std::optional<std::array<double, 2>> emission{};
  bool limit_energy = true;
  double spacing = 1.e-4;
  size_t max_trials = 100000;
  size_t max_queries = 1000000;
  size_t max_root_work = 10000000;
  /// Keep derivative failures as incomplete without tracing a second center.
  bool restart_center = true;
};

struct EventMember {
  PhotonResult result{};
  PhotonState launch{};
  double energy = 0.;
  size_t attempts = 0;
  size_t probes = 0;
  bool boundary = false;
  std::optional<std::array<double, 3>> sky{};
};

struct EventSample {
  ScreenDirection screen{};
  /// Center, then +1,-1,+2,-2 for a fan. Zero attempts means unlaunched.
  std::vector<EventMember> members{};
  DerivativeReason reason = DerivativeReason::NotRequested;
  /// Indexed by angular axis, then Cartesian component.
  std::optional<std::array<std::array<double, 3>, 2>> jacobian{};
  std::optional<std::array<PhotonState, 2>> sphere_columns{};
  std::optional<std::array<double, 2>> time_columns{};
};

/// Independent of calibrated legacy refinement. Submit the complete list.
struct EventRequest {
  EventPolicy policy{};
  std::string key{};
  size_t batch = 0;
  std::vector<BeamSample> samples{};
};

struct EventBatch {
  size_t first = 0;
  std::vector<EventSample> rows{};
};

/// Single sample on an initialized point camera. Caller owns the provider.
EventSample trace_event_sample(const BackgroundSpacetime& background,
                               const Camera& camera,
                               const std::array<double, 2>& pixel,
                               const TraceOptions& options,
                               const LightBeamOptions& beam,
                               const EventPolicy& policy);

namespace RayTracer_detail {
void validate_events(double epoch, double duration,
                     const PhotonOptions& settings);
void evolve_member(EventMember& member, EventSample& sample,
                   const BackgroundSpacetime& background, double epoch,
                   double duration, const PhotonOptions& settings,
                   const TraceOptions& options, const LightBeamOptions& beam,
                   const std::optional<std::array<PhotonState, 2>>& columns,
                   bool restart_center = true);
}  // namespace RayTracer_detail
}  // namespace ray_tracing
