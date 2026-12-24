// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/RayTracing/DirectionalKerrSchild.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

#include "Utilities/Autodiff/Autodiff.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
namespace {
// Visit matching components without relying on tensor packing or field offsets.
template <typename Function, typename First, typename... Rest>
void visit_fields(const Function& apply, const First& first, Rest&... rest) {
  const auto tensor = [&apply](const auto& x, auto&... ys) {
    for (size_t i = 0; i < x.size(); ++i) {
      apply(x[i], ys[i]...);
    }
  };
  if constexpr (requires { first.phi; }) {
    tensor(first.spacetime_metric, rest.spacetime_metric...);
    tensor(first.phi, rest.phi...);
    tensor(first.pi, rest.pi...);
  } else {
    apply(first.lapse, rest.lapse...);
    tensor(first.shift, rest.shift...);
    tensor(first.spatial_metric, rest.spatial_metric...);
    tensor(first.inverse_spatial_metric, rest.inverse_spatial_metric...);
    tensor(first.deriv_lapse, rest.deriv_lapse...);
    tensor(first.deriv_shift, rest.deriv_shift...);
    tensor(first.deriv_spatial_metric, rest.deriv_spatial_metric...);
    tensor(first.deriv_inverse_spatial_metric,
           rest.deriv_inverse_spatial_metric...);
    tensor(first.extrinsic_curvature, rest.extrinsic_curvature...);
  }
}

template <typename Fields, typename Projection>
std::optional<DirectionalFields<Fields>> evaluate(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const SpatialDirections& directions, const Projection& project) {
  // Overflow in a tangent must leave the ordinary field accessible.
  const ScopedFpeState disable_fpes(false);
  const auto recover = [&](const DirectionalFailure failure)
      -> std::optional<DirectionalFields<Fields>> {
    const auto point = hole.point(x);
    if (not point.has_value()) {
      return std::nullopt;
    }
    auto center = project(*point);
    bool finite = true;
    visit_fields(
        [&finite](const double value) {
          finite = finite and std::isfinite(value);
        },
        center);
    if (not finite) {
      return std::nullopt;
    }
    return DirectionalFields<Fields>{center, failure};
  };
  for (const auto& direction : directions) {
    for (const double seed : direction) {
      if (not std::isfinite(seed)) {
        return recover(DirectionalFailure::InvalidSeed);
      }
    }
  }
  Fields center{};
  std::array<Fields, 2> columns{};
  for (size_t a = 0; a < directions.size(); ++a) {
    tnsr::I<autodiff::dual, 3> active{};
    for (size_t i = 0; i < 3; ++i) {
      active.get(i) = x.get(i);
      autodiff::seed<1>(active.get(i), gsl::at(directions, a).get(i));
    }
    const auto point = hole.point(active);
    if (not point.has_value()) {
      return recover(DirectionalFailure::Unavailable);
    }
    bool valid = true;
    visit_fields(
        [a, &valid](const autodiff::dual& value, double& primal,
                    double& slope) {
          if (a == 0) {
            primal = autodiff::val(value);
          }
          slope = autodiff::derivative<1>(value);
          valid = valid and std::isfinite(primal) and
                  primal == autodiff::val(value) and std::isfinite(slope);
        },
        project(*point), center, gsl::at(columns, a));
    if (not valid) {
      return recover(DirectionalFailure::Unavailable);
    }
  }
  return DirectionalFields<Fields>{center, columns};
}
}  // namespace

std::optional<DirectionalFields<GhFields<double>>> directional_gh_fields(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const SpatialDirections& directions) {
  return evaluate<GhFields<double>>(
      hole, x, directions, [](const auto& point) { return point.gh_fields(); });
}

std::optional<DirectionalFields<ThreePlusOneFields<double>>>
directional_three_plus_one_fields(const KerrSchild& hole,
                                  const tnsr::I<double, 3>& x,
                                  const SpatialDirections& directions) {
  return evaluate<ThreePlusOneFields<double>>(
      hole, x, directions,
      [](const auto& point) { return point.three_plus_one_fields(); });
}
}  // namespace ray_tracing
