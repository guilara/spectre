// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/RayTracing/ThreePlusOneBeamRates.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <variant>

#include "Utilities/Autodiff/Autodiff.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
std::optional<DirectionalFields<GeodesicRates<double>>>
three_plus_one_beam_rates(
    const DirectionalFields<ThreePlusOneFields<double>>& sample,
    const tnsr::i<double, 3>& momentum,
    const std::array<tnsr::i<double, 3>, 2>& momentum_seeds) {
  const ScopedFpeState disable_fpes(false);
  using Result = DirectionalFields<GeodesicRates<double>>;
  const auto recover =
      [&](const DirectionalFailure reason) -> std::optional<Result> {
    const auto center = three_plus_one_geodesic_rates(sample.center, momentum);
    if (not center.has_value()) {
      return std::nullopt;
    }
    return Result{*center, reason};
  };
  if (const auto* failure =
          std::get_if<DirectionalFailure>(&sample.derivatives)) {
    return recover(*failure);
  }
  const auto& columns = std::get<0>(sample.derivatives);
  GeodesicRates<double> center{};
  std::array<GeodesicRates<double>, 2> slopes{};
  for (size_t a = 0; a < 2; ++a) {
    const auto& column = gsl::at(columns, a);
    ThreePlusOneFields<autodiff::dual> active{};
    tnsr::i<autodiff::dual, 3> p{};
    const auto seed = [](const auto& values, const auto& seeds, auto& result) {
      for (size_t i = 0; i < values.size(); ++i) {
        if (not std::isfinite(seeds[i])) {
          return false;
        }
        result[i] = values[i];
        autodiff::seed<1>(result[i], seeds[i]);
      }
      return true;
    };
    const auto& s = sample.center;
    if (not std::isfinite(column.lapse) or
        not seed(s.shift, column.shift, active.shift) or
        not seed(s.spatial_metric, column.spatial_metric,
                 active.spatial_metric) or
        not seed(s.inverse_spatial_metric, column.inverse_spatial_metric,
                 active.inverse_spatial_metric) or
        not seed(s.deriv_lapse, column.deriv_lapse, active.deriv_lapse) or
        not seed(s.deriv_shift, column.deriv_shift, active.deriv_shift) or
        not seed(s.deriv_spatial_metric, column.deriv_spatial_metric,
                 active.deriv_spatial_metric) or
        not seed(s.deriv_inverse_spatial_metric,
                 column.deriv_inverse_spatial_metric,
                 active.deriv_inverse_spatial_metric) or
        not seed(s.extrinsic_curvature, column.extrinsic_curvature,
                 active.extrinsic_curvature) or
        not seed(momentum, gsl::at(momentum_seeds, a), p)) {
      return recover(DirectionalFailure::InvalidSeed);
    }
    active.lapse = s.lapse;
    autodiff::seed<1>(active.lapse, column.lapse);
    const auto rates = three_plus_one_geodesic_rates(active, p);
    if (not rates.has_value()) {
      return recover(DirectionalFailure::Unavailable);
    }
    auto& slope = gsl::at(slopes, a);
    const auto extract = [a](const autodiff::dual& value, double& primal,
                             double& derivative) {
      if (a == 0) {
        primal = autodiff::val(value);
      }
      derivative = autodiff::derivative<1>(value);
      return primal == autodiff::val(value) and std::isfinite(derivative);
    };
    for (size_t i = 0; i < 3; ++i) {
      if (not extract(rates->position.get(i), center.position.get(i),
                      slope.position.get(i)) or
          not extract(rates->momentum.get(i), center.momentum.get(i),
                      slope.momentum.get(i))) {
        return recover(DirectionalFailure::Unavailable);
      }
    }
    if (not extract(rates->log_energy, center.log_energy, slope.log_energy)) {
      return recover(DirectionalFailure::Unavailable);
    }
  }
  return Result{center, slopes};
}
}  // namespace ray_tracing
