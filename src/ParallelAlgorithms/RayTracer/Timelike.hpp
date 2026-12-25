// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "Utilities/Gsl.hpp"

namespace ray_tracing {
class BackgroundSpacetime;

/// Inertial coordinates in geometric units, with contravariant u in txyz order.
struct TimelikeInitial {
  double epoch;
  std::array<double, 3> position;
  std::array<double, 4> four_velocity;
  double proper_time = 0.;
};

/// Positive error scales and coordinate step bounds. Trials include rejections.
struct TimelikeOptions {
  double abs_tol = 1.e-11;
  double rel_tol = 1.e-11;
  double initial_step = .1;
  double max_step = 1.;
  size_t max_trials = 100000;
};

/// Exact requested time and dense state. Momentum is covariant u_i/W.
/// Rates are coordinate derivatives of (x, momentum, log_energy, proper_time).
struct TimelikeSample {
  double epoch;
  std::array<double, 3> position;
  std::array<double, 4> four_velocity;
  double proper_time;
  std::array<double, 3> momentum;
  double lorentz_factor;
  double log_energy;
  double constraint;
  double normalization;
  std::array<double, 8> rates;
};

enum class TimelikeStatus {
  Success,
  InvalidInitial,
  Unavailable,
  InvalidMetric,
  StepUnderflow,
  WorkLimit,
  SolverFailure
};

/// Owned result. Only Success contains samples. Counters include both
/// directions.
struct TimelikeResult {
  TimelikeStatus status = TimelikeStatus::Success;
  std::string message{};
  double diagnostic_epoch = 0.;
  size_t branches = 0;
  size_t accepted = 0;
  size_t rejected = 0;
  size_t evaluations = 0;
  double min_step = 0.;
  double max_step = 0.;
  std::vector<TimelikeSample> samples{};
};

/// Initialize the background over the union of the initial and requested times.
/// Epochs must be finite, nonempty and strictly increasing. Malformed arguments
/// throw invalid_argument. Runtime failures return status and no partial orbit.
TimelikeResult integrate_timelike(
    gsl::not_null<BackgroundSpacetime*> background,
    const TimelikeInitial& initial, const std::vector<double>& epochs,
    const TimelikeOptions& options = {});
}  // namespace ray_tracing
