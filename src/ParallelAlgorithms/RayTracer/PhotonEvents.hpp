// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <optional>

namespace ray_tracing {
class BackgroundSpacetime;

/// Inertial position, normalized covariant spatial momentum, log(E/E_c).
using PhotonState = std::array<double, 7>;

enum class PhotonStop {
  Source = 0,
  EnergyLimit = 1,
  EscapeRadius = 2,
  TimeLimit = 3,
  SupportEnd = 4,
  TrialLimit = 5,
  QueryLimit = 6,
  RootLimit = 7,
  Unavailable = 8,
  InvalidData = 9,
  Failed = 10,
  Ambiguous = 11
};
enum class SourceVisibility { Reached = 0, Excluded = 1, Unknown = 2 };
enum class SourceEvidence {
  Crossing = 0,
  EmptySupport = 1,
  SearchedSupport = 2,
  Incomplete = 3
};

struct PhotonOptions {
  double radius = 0.;
  /// Inclusive coordinate epochs, earliest first. Absent means always on.
  std::optional<std::array<double, 2>> emission{};
  std::optional<double> energy_limit{5.};
  std::optional<double> escape_radius{};
  double abs_tol = 1.e-6;
  double rel_tol = 1.e-6;
  size_t max_trials = 100000;
  size_t max_queries = 1000000;
  size_t max_root_work = 10000000;
};

struct PhotonPoint {
  double epoch;
  PhotonState state;
};

struct PhotonResult {
  PhotonStop stop = PhotonStop::Failed;
  SourceVisibility visibility = SourceVisibility::Unknown;
  SourceEvidence evidence = SourceEvidence::Incomplete;
  /// Absent on unresolved progress, invalid data or failure.
  std::optional<PhotonPoint> event{};
  /// Last validated launch or fully searched step, never past the stop.
  std::optional<PhotonPoint> safe{};
  /// Absolute coordinate times, in tracing order, including transparent spans.
  std::array<double, 2> searched{};
  /// From launch to event, or to last safe progress on failure.
  double elapsed = 0.;
  /// Estimated dense root roundoff in time units, excluding ODE error.
  double time_uncertainty = 0.;
  std::optional<double> diagnostic_epoch{};
  bool outward = false;
  /// Unresolved contact or a resolved radial cosine below 0.001.
  bool grazing = false;
  bool ambiguous = false;
  bool at_source = false;
  bool at_energy = false;
  bool at_escape = false;
  bool at_support_end = false;
  bool at_time_limit = false;
  size_t trials = 0;
  size_t accepted = 0;
  size_t rejected = 0;
  size_t queries = 0;
  size_t root_work = 0;
};

/// Trace a future null momentum backward for at most duration > 0 on an
/// initialized background. Supply a normalized state from a valid launch.
/// Only outward crossings of the coordinate sphere during emission count.
/// Outside support it is transparent. Limits give no capture evidence.
/// No history or derivative is produced. Malformed settings throw.
PhotonResult trace_photon(const BackgroundSpacetime& background,
                          const PhotonState& launch, double epoch,
                          double duration, const PhotonOptions& options);

namespace PhotonEvents_detail {
/// Samples of one accepted dense step at ordered fractions including 0 and 1.
struct DenseStep {
  // Difference between rounded epoch spacing and the proposed RK step,
  // relative to the epoch spacing (bounded in the driver).
  double spacing_error = 0.;
  std::array<double, 9> fraction{};
  std::array<PhotonState, 9> state{};
};
struct Event {
  PhotonStop stop;
  double fraction;
  double uncertainty;
  bool source;
  bool energy;
  bool escape;
  bool grazing;
};
/// Only search for source crossings where emission is active. A step reaching
/// the start of emission from outside may admit just its final point.
std::optional<Event> resolve(const DenseStep& step,
                             const PhotonOptions& options, bool emitting,
                             bool final_point_only, size_t& work);
}  // namespace PhotonEvents_detail
}  // namespace ray_tracing
