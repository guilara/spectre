// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/RayTracing/InternalKerrBeamRates.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <variant>

#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
namespace {
// Two independent directional derivatives of one scalar. Branches in the
// rescaled Kerr primitives compare only values. Keep the three components
// explicit so the compiler can keep arithmetic in scalar registers.
struct KerrDual {
  double value, first, second;
  KerrDual(double a = 0, double b = 0, double c = 0)
      : value(a), first(b), second(c) {}
  friend KerrDual operator+(const KerrDual& a, const KerrDual& b) {
    return {a.value + b.value, a.first + b.first, a.second + b.second};
  }
  friend KerrDual operator-(const KerrDual& a, const KerrDual& b) {
    return {a.value - b.value, a.first - b.first, a.second - b.second};
  }
  friend KerrDual operator-(const KerrDual& a) {
    return {-a.value, -a.first, -a.second};
  }
  friend KerrDual operator*(const KerrDual& a, const KerrDual& b) {
    return {a.value * b.value, a.first * b.value + a.value * b.first,
            a.second * b.value + a.value * b.second};
  }
  friend KerrDual operator/(const KerrDual& a, const KerrDual& b) {
    const double result = a.value / b.value;
    return {result, (a.first - result * b.first) / b.value,
            (a.second - result * b.second) / b.value};
  }
  friend KerrDual sqrt(const KerrDual& a) {
    const double result = std::sqrt(a.value);
    return {result, a.first / (2 * result), a.second / (2 * result)};
  }
  friend KerrDual abs(const KerrDual& a) { return a.value < 0 ? -a : a; }
  friend bool operator>(const KerrDual& a, const KerrDual& b) {
    return a.value > b.value;
  }
  friend bool operator<(const KerrDual& a, const KerrDual& b) {
    return a.value < b.value;
  }
  friend bool operator<=(const KerrDual& a, const KerrDual& b) {
    return a.value <= b.value;
  }
  friend bool operator>=(const KerrDual& a, const KerrDual& b) {
    return a.value >= b.value;
  }
  friend bool operator==(const KerrDual& a, const KerrDual& b) {
    return a.value == b.value;
  }
  KerrDual& operator+=(const KerrDual& b) { return *this = *this + b; }
  KerrDual& operator-=(const KerrDual& b) { return *this = *this - b; }
  KerrDual& operator/=(const KerrDual& b) { return *this = *this / b; }
};

bool finite_components(const KerrDual& x) {
  return std::isfinite(x.value) and std::isfinite(x.first) and
         std::isfinite(x.second);
}
}  // namespace

std::optional<DirectionalFields<GeodesicRates<double>>>
internal_kerr_beam_rates(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const tnsr::i<double, 3>& momentum, const SpatialDirections& directions,
    const std::array<tnsr::i<double, 3>, 2>& momentum_seeds) {
  const ScopedFpeState disable_fpes(false);
  using Result = DirectionalFields<GeodesicRates<double>>;
  const auto recover =
      [&](const DirectionalFailure reason) -> std::optional<Result> {
    const auto center = compact_kerr_geodesic_rates(hole, x, momentum);
    if (not center.has_value()) {
      return std::nullopt;
    }
    return Result{*center, reason};
  };
  for (size_t a = 0; a < 2; ++a) {
    for (size_t i = 0; i < 3; ++i) {
      if (not std::isfinite(gsl::at(directions, a).get(i)) or
          not std::isfinite(gsl::at(momentum_seeds, a).get(i))) {
        return recover(DirectionalFailure::InvalidSeed);
      }
    }
  }

  tnsr::I<KerrDual, 3> position{};
  tnsr::i<KerrDual, 3> p{};
  for (size_t i = 0; i < 3; ++i) {
    position.get(i) = {x.get(i), directions[0].get(i), directions[1].get(i)};
    p.get(i) = {momentum.get(i), momentum_seeds[0].get(i),
                momentum_seeds[1].get(i)};
  }
  const auto rates = detail::compact_kerr_rates(
      hole, position, p,
      [](const KerrDual& x_value) { return finite_components(x_value); });
  if (not rates) {
    return recover(DirectionalFailure::Unavailable);
  }
  GeodesicRates<double> center{};
  std::array<GeodesicRates<double>, 2> slopes{};
  const auto extract = [](const KerrDual& x_value, double& value, double& first,
                          double& second) {
    value = x_value.value;
    first = x_value.first;
    second = x_value.second;
    return finite_components(x_value);
  };
  for (size_t i = 0; i < 3; ++i) {
    if (not extract(rates->position.get(i), center.position.get(i),
                    slopes[0].position.get(i), slopes[1].position.get(i)) or
        not extract(rates->momentum.get(i), center.momentum.get(i),
                    slopes[0].momentum.get(i), slopes[1].momentum.get(i))) {
      return recover(DirectionalFailure::Unavailable);
    }
  }
  if (not extract(rates->log_energy, center.log_energy, slopes[0].log_energy,
                  slopes[1].log_energy)) {
    return recover(DirectionalFailure::Unavailable);
  }
  return Result{center, slopes};
}
}  // namespace ray_tracing
