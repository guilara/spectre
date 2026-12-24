// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>

#include "PointwiseFunctions/RayTracing/GeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"

namespace ray_tracing {
namespace detail {
// The caller guards floating-point exceptions and checks active slopes.
template <typename T, typename Check>
std::optional<GeodesicRates<T>> compact_kerr_rates(
    const KerrSchild& hole, const tnsr::I<T, 3>& x,
    const tnsr::i<T, 3>& momentum, const Check& check_primitive) {
  const auto point = hole.point(x);
  if (not point or not check_primitive(point->h)) {
    return std::nullopt;
  }
  const auto& q = *point;
  const auto finite = [](const T& value) {
    constexpr double bound = std::numeric_limits<double>::max();
    return value >= -bound and value <= bound;
  };
  using std::sqrt;
  const T lapse = 1. / sqrt(1. + 2. * q.h);
  if (not(lapse > 0. and finite(lapse))) {
    return std::nullopt;
  }
  const T b = 2. * q.h * lapse * lapse;
  T lp = 0.;
  for (size_t i = 0; i < 3; ++i) {
    if (not finite(momentum.get(i)) or not check_primitive(q.l.get(i)) or
        not check_primitive(q.deriv_h.get(i))) {
      return std::nullopt;
    }
    lp += q.l.get(i) * momentum.get(i);
  }
  GeodesicRates<T> rates{};
  tnsr::I<T, 3> v{};
  T d = 0.;
  T v_dot_dh = 0.;
  T l_dot_dh = 0.;
  for (size_t i = 0; i < 3; ++i) {
    v.get(i) = momentum.get(i) - b * q.l.get(i) * lp;
    d += q.l.get(i) * v.get(i);
    v_dot_dh += v.get(i) * q.deriv_h.get(i);
    l_dot_dh += q.l.get(i) * q.deriv_h.get(i);
    rates.position.get(i) = lapse * v.get(i) - b * q.l.get(i);
  }
  // For stationary unboosted Kerr, l has unit Euclidean length and
  // (l.grad)l vanishes. Thus l_mu t^mu = d + lapse, and contracting
  // partial_i l_j with t^j or v^j gives the same result. No null condition
  // on the photon is needed, even when this contraction vanishes.
  const T c = d + lapse;
  T vv_dl = 0.;
  for (size_t i = 0; i < 3; ++i) {
    T dl_v = 0.;
    for (size_t j = 0; j < 3; ++j) {
      const T& dl = q.deriv_l.get(i, j);
      if (not check_primitive(dl)) {
        return std::nullopt;
      }
      dl_v += dl * v.get(j);
    }
    vv_dl += v.get(i) * dl_v;
    rates.momentum.get(i) =
        lapse * (q.deriv_h.get(i) * c * c + 2. * q.h * c * dl_v);
  }
  rates.log_energy =
      lapse * lapse *
      ((2. * d + lapse) * v_dot_dh + 2. * q.h * (vv_dl + d * d * l_dot_dh));
  if (not finite(rates.log_energy)) {
    return std::nullopt;
  }
  for (size_t i = 0; i < 3; ++i) {
    rates.momentum.get(i) -= rates.log_energy * momentum.get(i);
    if (not finite(rates.position.get(i)) or
        not finite(rates.momentum.get(i))) {
      return std::nullopt;
    }
  }
  return rates;
}
}  // namespace detail

/// Coordinate-time rates for stationary, unboosted Kerr-Schild in inertial
/// Cartesian coordinates. Supply k_i/E without projection. Returns nullopt
/// outside the point domain, for nonfinite required primitives, momentum or
/// rates, or for invalid lapse. No full metric projection is required.
inline std::optional<GeodesicRates<double>> compact_kerr_geodesic_rates(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const tnsr::i<double, 3>& momentum) {
  const ScopedFpeState disable_fpes(false);
  return detail::compact_kerr_rates(hole, x, momentum,
                                    [](double v) { return std::isfinite(v); });
}
}  // namespace ray_tracing
