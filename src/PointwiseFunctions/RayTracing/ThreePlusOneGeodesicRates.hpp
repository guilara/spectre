// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <limits>
#include <optional>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/RayTracing/GeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/ThreePlusOneFields.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"

namespace ray_tracing {
namespace detail {
template <typename T>
bool finite_component(const T& x) {
  constexpr double bound = std::numeric_limits<double>::max();
  return x >= -bound and x <= bound;
}

template <typename Tensor>
bool finite_components(const Tensor& tensor) {
  for (const auto& value : tensor) {
    if (not finite_component(value)) {
      return false;
    }
  }
  return true;
}

template <typename T>
bool valid_three_plus_one_inputs(const ThreePlusOneFields<T>& s,
                                 const tnsr::i<T, 3>& momentum) {
  const auto& m = s.inverse_spatial_metric;
  if (not(s.lapse > 0. and finite_component(s.lapse) and
          finite_components(s.shift) and finite_components(s.spatial_metric) and
          finite_components(m) and finite_components(s.deriv_lapse) and
          finite_components(s.deriv_shift) and
          finite_components(s.deriv_spatial_metric) and
          finite_components(s.deriv_inverse_spatial_metric) and
          finite_components(s.extrinsic_curvature) and
          finite_components(momentum))) {
    return false;
  }
  // Positive LDL^T pivots of the supplied inverse spatial metric.
  const T& first = m.get(0, 0);
  if (not(first > 0.)) {
    return false;
  }
  const T l10 = m.get(1, 0) / first;
  const T l20 = m.get(2, 0) / first;
  const T second = m.get(1, 1) - l10 * m.get(1, 0);
  if (not(second > 0. and finite_component(second))) {
    return false;
  }
  const T residual = m.get(2, 1) - l20 * m.get(1, 0);
  const T third =
      m.get(2, 2) - l20 * m.get(2, 0) - (residual / second) * residual;
  return third > 0. and finite_component(third);
}
}  // namespace detail

/// Normalized inertial coordinate-time rates at one event. The input
/// momentum is k_i/E and may be off the null constraint. Position rates
/// are dimensionless. Momentum and log-energy rates have inverse length
/// units. Use the supplied inverse metric, its gradients and K directly.
/// All 70 primal components must be finite, including the spatial metric
/// and its gradients, which otherwise do not enter. No consistency between
/// independently supplied fields is assumed. Return nullopt for invalid
/// inputs, nonpositive lapse or inverse metric pivots, or nonfinite primal
/// rates. Active callers must check their derivatives separately.
template <typename T>
std::optional<GeodesicRates<T>> three_plus_one_geodesic_rates(
    const ThreePlusOneFields<T>& fields, const tnsr::i<T, 3>& momentum) {
  const ScopedFpeState disable_fpes(false);
  if (not detail::valid_three_plus_one_inputs(fields, momentum)) {
    return std::nullopt;
  }
  tnsr::I<T, 3> v{};
  GeodesicRates<T> result{};
  for (size_t i = 0; i < 3; ++i) {
    v.get(i) = 0.;
    for (size_t j = 0; j < 3; ++j) {
      v.get(i) += fields.inverse_spatial_metric.get(i, j) * momentum.get(j);
    }
    result.position.get(i) = fields.lapse * v.get(i) - fields.shift.get(i);
  }
  result.log_energy = 0.;
  for (size_t i = 0; i < 3; ++i) {
    result.log_energy -= v.get(i) * fields.deriv_lapse.get(i);
    for (size_t j = 0; j < 3; ++j) {
      result.log_energy += fields.lapse * fields.extrinsic_curvature.get(i, j) *
                           v.get(i) * v.get(j);
    }
  }
  for (size_t i = 0; i < 3; ++i) {
    T force = -fields.deriv_lapse.get(i);
    for (size_t j = 0; j < 3; ++j) {
      force += momentum.get(j) * fields.deriv_shift.get(i, j);
      for (size_t k = 0; k < 3; ++k) {
        force -= 0.5 * fields.lapse * momentum.get(j) * momentum.get(k) *
                 fields.deriv_inverse_spatial_metric.get(i, j, k);
      }
    }
    result.momentum.get(i) = force - result.log_energy * momentum.get(i);
  }
  if (not detail::finite_components(result.position) or
      not detail::finite_components(result.momentum) or
      not detail::finite_component(result.log_energy)) {
    return std::nullopt;
  }
  return result;
}
}  // namespace ray_tracing
