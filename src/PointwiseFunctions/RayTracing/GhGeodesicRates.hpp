// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/RayTracing/GhFields.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"

namespace ray_tracing {
/// Inertial coordinate-time derivatives of position, normalized covariant
/// photon momentum and log(E/E_c), in that order.
template <typename T>
struct GeodesicRates {
  tnsr::I<T, 3> position;
  tnsr::i<T, 3> momentum;
  T log_energy;
};

/// Evaluate the normalized geodesic equations at one event, including for
/// off-constraint momentum k_i/E. The GH pi tensor denotes P, not k_i/E.
/// Uses only spatial P in the contractions but requires finite primal inputs
/// in all slots. Returns nullopt for nonpositive spatial pivots or lapse
/// squared, or nonfinite primal rates. Intermediate values must be
/// representable. Active callers must check their derivative components.
/// Position rates are dimensionless, the remaining rates are inverse lengths.
template <typename T>
std::optional<GeodesicRates<T>> gh_geodesic_rates(
    const GhFields<T>& fields, const tnsr::i<T, 3>& momentum) {
  const ScopedFpeState disable_fpes(false);
  const auto finite = [](const T& x) {
    constexpr double bound = std::numeric_limits<double>::max();
    return x >= -bound and x <= bound;
  };
  const auto valid = [&finite](const auto& tensor) {
    for (const auto& x : tensor) {
      if (not finite(x)) {
        return false;
      }
    }
    return true;
  };
  const auto& g = fields.spacetime_metric;
  if (not valid(g) or not valid(fields.phi) or not valid(fields.pi) or
      not valid(momentum)) {
    return std::nullopt;
  }

  // Factor the spatial block as L D L^T. Positive pivots test positive
  // definiteness and the same factorization supplies both inverse actions.
  const T& d1 = g.get(1, 1);
  if (not(d1 > 0.)) {
    return std::nullopt;
  }
  const T l21 = g.get(2, 1) / d1;
  const T l31 = g.get(3, 1) / d1;
  const T d2 = g.get(2, 2) - l21 * g.get(2, 1);
  if (not(d2 > 0. and finite(d2))) {
    return std::nullopt;
  }
  const T residual = g.get(3, 2) - l31 * g.get(2, 1);
  const T l32 = residual / d2;
  const T d3 = g.get(3, 3) - l31 * g.get(3, 1) - l32 * residual;
  if (not(d3 > 0. and finite(d3))) {
    return std::nullopt;
  }
  const auto solve = [&](const T& a, const T& b, const T& c) {
    const T y = b - l21 * a;
    tnsr::I<T, 3> result{};
    result.get(2) = (c - l31 * a - l32 * y) / d3;
    result.get(1) = y / d2 - l32 * result.get(2);
    result.get(0) = a / d1 - l21 * result.get(1) - l31 * result.get(2);
    return result;
  };
  const auto shift = solve(g.get(0, 1), g.get(0, 2), g.get(0, 3));
  const auto v = solve(momentum.get(0), momentum.get(1), momentum.get(2));
  T lapse_squared = -g.get(0, 0);
  for (size_t i = 0; i < 3; ++i) {
    lapse_squared += shift.get(i) * g.get(0, i + 1);
  }
  if (not(lapse_squared > 0. and finite(lapse_squared))) {
    return std::nullopt;
  }
  using std::sqrt;
  const T lapse = sqrt(lapse_squared);
  GeodesicRates<T> rates{};
  tnsr::A<T, 3> tangent{};
  tangent.get(0) = 1. / lapse;
  for (size_t i = 0; i < 3; ++i) {
    rates.position.get(i) = lapse * v.get(i) - shift.get(i);
    tangent.get(i + 1) = v.get(i) - shift.get(i) * tangent.get(0);
  }
  rates.log_energy = 0.;
  for (size_t i = 0; i < 3; ++i) {
    T force = 0.;
    for (size_t a = 0; a < 4; ++a) {
      for (size_t b = 0; b < 4; ++b) {
        force += fields.phi.get(i, a, b) * tangent.get(a) * tangent.get(b);
      }
    }
    rates.momentum.get(i) = 0.5 * lapse * force;
    rates.log_energy += v.get(i) * rates.momentum.get(i);
    for (size_t j = 0; j < 3; ++j) {
      T term = fields.pi.get(i + 1, j + 1);
      for (size_t k = 0; k < 3; ++k) {
        term -= v.get(k) * fields.phi.get(k, i + 1, j + 1);
      }
      rates.log_energy += 0.5 * lapse * v.get(i) * v.get(j) * term;
    }
  }
  for (size_t i = 0; i < 3; ++i) {
    rates.momentum.get(i) -= rates.log_energy * momentum.get(i);
  }
  if (not valid(rates.position) or not valid(rates.momentum) or
      not finite(rates.log_energy)) {
    return std::nullopt;
  }
  return rates;
}
}  // namespace ray_tracing
