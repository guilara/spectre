// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <type_traits>

#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
/// Generalized harmonic data at an inertial event, with signature -+++.
/// Phi is the spatial gradient of g and P = (shift . Phi - dt g) / lapse.
template <typename T>
struct GhFields {
  tnsr::aa<T, 3> spacetime_metric;
  tnsr::iaa<T, 3> phi;
  tnsr::aa<T, 3> pi;
};

/// Inertial 3+1 fields and spatial partials (derivative index first).
template <typename T>
struct ThreePlusOneFields {
  T lapse;
  tnsr::I<T, 3> shift;
  tnsr::ii<T, 3> spatial_metric;
  tnsr::II<T, 3> inverse_spatial_metric;
  tnsr::i<T, 3> deriv_lapse;
  tnsr::iJ<T, 3> deriv_shift;
  tnsr::ijj<T, 3> deriv_spatial_metric;
  tnsr::iJJ<T, 3> deriv_inverse_spatial_metric;
  tnsr::ii<T, 3> extrinsic_curvature;
};

/// Stationary Kerr-Schild primitives shared by both projections.
/// The null one-form is (1,l), raised with the flat metric. Its spatial
/// components are distinct from a ray direction. H includes no factor of two.
template <typename T>
struct KerrSchildPoint {
  T r;
  T h;
  tnsr::i<T, 3> l;
  tnsr::i<T, 3> deriv_r;
  tnsr::i<T, 3> deriv_h;
  tnsr::ij<T, 3> deriv_l;

  /// Return all 50 independent GH components, including temporal P slots.
  GhFields<T> gh_fields() const;

  /// Return the spatial decomposition with K = -Lie_n(gamma)/2.
  ThreePlusOneFields<T> three_plus_one_fields() const;
};

/*!
 * \brief Unboosted Kerr hole in inertial Cartesian coordinates.
 *
 * Mass and coordinates have units of length. The spin is dimensionless.
 * There is no black-hole velocity parameter. Observer motion is independent.
 * Call point() once and project the result onto either or both field sets.
 * The arithmetic accepts an ordered real scalar or a first-order dual with
 * scalar comparisons and sqrt. No position or intermediate is made passive.
 */
struct KerrSchild {
  double mass;
  std::array<double, 3> dimensionless_spin;
  std::array<double, 3> center;

  /// Require finite parameters, nonnegative mass and spin norm at most one.
  bool valid() const;

  /// Evaluate the positive oblate branch, including inside the horizon.
  /// Return nullopt for invalid parameters, nonfinite coordinates or r=0
  /// (the closed coordinate disk including the ring, or the origin relative
  /// to the center for a nonrotating hole). For zero mass the fields are
  /// flat away from the center, where the null form is undefined.
  /// Relative offsets, fields and their derivatives must be representable.
  template <typename T>
  std::optional<KerrSchildPoint<T>> point(const tnsr::I<T, 3>& x) const;
};

template <typename T>
std::optional<KerrSchildPoint<T>> KerrSchild::point(
    const tnsr::I<T, 3>& x) const {
  if (not valid()) {
    return std::nullopt;
  }
  // Normalize lengths before solving the quartic so that large distances
  // do not enter to the fourth power. Keep the scale active as well.
  tnsr::I<T, 3> y{}, a{};
  T scale = 0.;
  for (size_t i = 0; i < 3; ++i) {
    y.get(i) = x.get(i) - gsl::at(center, i);
    a.get(i) = mass * gsl::at(dimensionless_spin, i);
    constexpr double largest = std::numeric_limits<double>::max();
    if constexpr (std::is_floating_point_v<T>) {
      if (not std::isfinite(y.get(i))) {
        return std::nullopt;
      }
    } else if (not(y.get(i) <= largest and y.get(i) >= -largest)) {
      return std::nullopt;
    }
    using std::abs;
    if (abs(y.get(i)) > scale) {
      scale = abs(y.get(i));
    }
    if (abs(a.get(i)) > scale) {
      scale = abs(a.get(i));
    }
  }
  if (scale == 0.) {
    return std::nullopt;
  }
  T a_squared = 0.;
  T y_squared = 0.;
  T dot = 0.;
  for (size_t i = 0; i < 3; ++i) {
    y.get(i) /= scale;
    a.get(i) /= scale;
    y_squared += y.get(i) * y.get(i);
    a_squared += a.get(i) * a.get(i);
    dot += a.get(i) * y.get(i);
  }
  // r^2 - s^2 = 2q and r s = a.y. Solve for the larger magnitude
  // first to avoid cancellation near the disk.
  const T q = 0.5 * (y_squared - a_squared);
  if (q <= 0. and dot == 0.) {
    return std::nullopt;
  }
  using std::sqrt;
  // Near the ring both q and dot can be tiny even after normalization.
  using std::abs;
  const T larger = abs(q) > abs(dot) ? T{abs(q)} : T{abs(dot)};
  const T small = abs(q) > abs(dot) ? dot : q;
  const T ratio = small / larger;
  const T sigma = 2. * larger * sqrt(1. + ratio * ratio);
  T r{};
  T s{};
  if (q >= 0.) {
    r = sqrt(0.5 * sigma + q);
    s = dot / r;
  } else {
    s = sqrt(0.5 * sigma - q);
    if (dot < 0.) {
      s = -s;
    }
    r = dot / s;
  }
  KerrSchildPoint<T> result{};
  result.r = scale * r;
  const T m = mass / scale;
  result.h = m * r / sigma;
  const T denominator = r * r + a_squared;
  for (size_t i = 0; i < 3; ++i) {
    const size_t j = (i + 1) % 3;
    const size_t k = (i + 2) % 3;
    // y = r l + a cross l.
    result.l.get(i) = (r * y.get(i) + s * a.get(i) - a.get(j) * y.get(k) +
                       a.get(k) * y.get(j)) /
                      denominator;
  }
  for (size_t j = 0; j < 3; ++j) {
    // These are derivatives at fixed normalization. Restore physical
    // inverse length for the dimensionless fields.
    const T dr = (r * y.get(j) + s * a.get(j)) / sigma;
    const T ds = (r * a.get(j) - s * y.get(j)) / sigma;
    result.deriv_r.get(j) = dr;
    result.deriv_h.get(j) =
        (m * dr - 2. * result.h * (r * dr + s * ds)) / sigma / scale;
    for (size_t i = 0; i < 3; ++i) {
      const T cross = a.get((i + 1) % 3) * (j == (i + 2) % 3 ? 1. : 0.) -
                      a.get((i + 2) % 3) * (j == (i + 1) % 3 ? 1. : 0.);
      result.deriv_l.get(j, i) =
          (dr * (y.get(i) - 2. * r * result.l.get(i)) + ds * a.get(i) +
           r * (i == j ? 1. : 0.) - cross) /
          denominator / scale;
    }
  }
  return result;
}

template <typename T>
GhFields<T> KerrSchildPoint<T>::gh_fields() const {
  GhFields<T> result{};
  using std::sqrt;
  const T shift_over_lapse = 2. * h / sqrt(1. + 2. * h);
  for (size_t a = 0; a < 4; ++a) {
    const T la = a == 0 ? T{1.} : l.get(a - 1);
    for (size_t b = a; b < 4; ++b) {
      const T lb = b == 0 ? T{1.} : l.get(b - 1);
      const T product = la * lb;
      const double flat = a == b ? (a == 0 ? -1. : 1.) : 0.;
      result.spacetime_metric.get(a, b) = flat + 2. * h * product;
      T along_l = 0.;
      for (size_t i = 0; i < 3; ++i) {
        const T dla = a == 0 ? T{0.} : deriv_l.get(i, a - 1);
        const T dlb = b == 0 ? T{0.} : deriv_l.get(i, b - 1);
        result.phi.get(i, a, b) =
            2. * (deriv_h.get(i) * product + h * (dla * lb + la * dlb));
        along_l += l.get(i) * result.phi.get(i, a, b);
      }
      // Only this provider assumes a stationary metric.
      result.pi.get(a, b) = shift_over_lapse * along_l;
    }
  }
  return result;
}

template <typename T>
ThreePlusOneFields<T> KerrSchildPoint<T>::three_plus_one_fields() const {
  ThreePlusOneFields<T> result{};
  using std::sqrt;
  const T lapse_squared = 1. / (1. + 2. * h);
  result.lapse = sqrt(lapse_squared);
  const T factor = 2. * h * lapse_squared;
  T along_l = 0.;
  for (size_t i = 0; i < 3; ++i) {
    along_l += l.get(i) * deriv_h.get(i);
    result.shift.get(i) = factor * l.get(i);
    result.deriv_lapse.get(i) = -result.lapse * lapse_squared * deriv_h.get(i);
    const T df = 2. * lapse_squared * lapse_squared * deriv_h.get(i);
    for (size_t j = 0; j < 3; ++j) {
      result.deriv_shift.get(i, j) = df * l.get(j) + factor * deriv_l.get(i, j);
      for (size_t k = j; k < 3; ++k) {
        const T product = l.get(j) * l.get(k);
        const T dp =
            deriv_l.get(i, j) * l.get(k) + l.get(j) * deriv_l.get(i, k);
        result.deriv_spatial_metric.get(i, j, k) =
            2. * (deriv_h.get(i) * product + h * dp);
        result.deriv_inverse_spatial_metric.get(i, j, k) =
            -df * product - factor * dp;
      }
    }
  }
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = i; j < 3; ++j) {
      const double delta = i == j ? 1. : 0.;
      const T product = l.get(i) * l.get(j);
      result.spatial_metric.get(i, j) = delta + 2. * h * product;
      result.inverse_spatial_metric.get(i, j) = delta - factor * product;
      // Stationary Lie derivative using l^k d_k l_i = 0.
      result.extrinsic_curvature.get(i, j) =
          result.lapse *
          (l.get(i) * deriv_h.get(j) + l.get(j) * deriv_h.get(i) +
           h * (deriv_l.get(i, j) + deriv_l.get(j, i) +
                2. * product * along_l));
    }
  }
  return result;
}
}  // namespace ray_tracing
