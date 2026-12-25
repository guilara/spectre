// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing::RayTracer_detail {
/// Odeint error checker for the packed ray or scaled beam. The controller
/// owns the error buffer and expects the component errors normalized in place.
struct RayErrorChecker {
  /// Absolute tolerance shared by all components.
  double abs_tol;
  /// Relative tolerance shared by all components.
  double rel_tol;
  // Zero selects the original component checker.
  double length = 0.;
  double angular_abs = 0.;
  double angular_rel = 0.;
  double storage_length = 1.;

  /// Preserve the default unit coefficients and infinity norm. A plain
  /// runtime_error fails this trajectory before the step adjuster runs.
  template <typename Algebra, typename State>
  double error(Algebra& /*algebra*/, const State& state, const State& rate,
               State& difference, const double step) const {
    // Overflow must reach the finite checks even on hosts with traps enabled.
    const ScopedFpeState no_traps(false);
    if (not std::isfinite(step) or step == 0.) {
      throw std::runtime_error("Invalid ray error-control step");
    }
    double maximum = 0.;
    if (length != 0.) {
      for (size_t i = 0; i < (state.size() == 7 ? 7 : 14); ++i) {
        const bool angular = i >= 7;
        const auto magnitude = [i, angular](const State& values) {
          return angular
                     ? std::hypot(gsl::at(values, i), gsl::at(values, i + 7))
                     : std::abs(gsl::at(values, i));
        };
        double floor = angular ? angular_abs : abs_tol;
        if (i % 7 < 3)
          floor *= length / (angular ? storage_length : 1.);
        if (angular)
          floor *= std::sqrt(2.);
        const double scale =
            floor + (angular ? angular_rel : rel_tol) *
                        (magnitude(state) + std::abs(step) * magnitude(rate));
        const double value = magnitude(difference) / scale;
        if (!(floor > 0.) || !(scale > 0.) || !std::isfinite(scale) ||
            !std::isfinite(value))
          throw std::runtime_error("Invalid physical ray error");
        gsl::at(difference, i) = value;
        if (angular)
          gsl::at(difference, i + 7) = value;
        maximum = std::max(maximum, value);
      }
      return maximum;
    }
    for (size_t i = 0; i < state.size(); ++i) {
      const double scale =
          abs_tol + rel_tol * (std::abs(gsl::at(state, i)) +
                               std::abs(step) * std::abs(gsl::at(rate, i)));
      if (not std::isfinite(scale) or scale <= 0.) {
        throw std::runtime_error("Invalid ray error scale at component " +
                                 std::to_string(i));
      }
      auto& component = gsl::at(difference, i);
      component = std::abs(component) / scale;
      if (not std::isfinite(component)) {
        throw std::runtime_error("Nonfinite ray error at component " +
                                 std::to_string(i));
      }
      maximum = std::max(maximum, component);
    }
    return maximum;
  }
};

/// Require strictly ordered finite times, including on internal retries.
inline void check_progress(const double start, const double end,
                           const double direction) {
  if (not std::isfinite(start) or not std::isfinite(end) or
      not(direction > 0. ? end > start : end < start)) {
    throw std::runtime_error("Ray step failed to advance coordinate time");
  }
}

/// Validate the requested endpoint. Only an exactly zero duration permits
/// an empty interval.
inline double ray_end_time(const double start, const double duration) {
  const ScopedFpeState no_traps(false);
  if (not std::isfinite(start) or not std::isfinite(duration)) {
    throw std::runtime_error("Nonfinite ray integration interval");
  }
  const double end = start + duration;
  if (duration != 0.) {
    check_progress(start, end, duration);
  }
  return end;
}

/// Determine whether to clip before adding a potentially overflowing step. For
/// ordinary proposals compare the rounded sum as in the original dense stepping
/// loop.
inline bool needs_clipping(const double time, const double step,
                           const double end, const double direction) {
  if (not std::isfinite(step) or not std::isfinite(time) or
      not std::isfinite(end) or not(direction > 0. ? step > 0. : step < 0.)) {
    throw std::runtime_error("Invalid signed ray step");
  }
  const double larger = std::max(std::abs(time), std::abs(step));
  if (larger >= 0x1p1023 and std::signbit(time) == std::signbit(step)) {
    // The distance to DBL_MAX is exact here. Overflow in round-to-nearest
    // starts half an ulp (2^970) beyond that last finite number.
    const double remaining = std::numeric_limits<double>::max() - larger;
    if (std::min(std::abs(time), std::abs(step)) - remaining >= 0x1p970) {
      check_progress(time, end, direction);
      return true;
    }
  }
  const double next = time + step;
  check_progress(time, next, direction);
  if (direction > 0. ? next > end : next < end) {
    check_progress(time, end, direction);
    return true;
  }
  return false;
}
}  // namespace ray_tracing::RayTracer_detail
