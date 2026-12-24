// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/RayTracing/CompactKerrBeamRates.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <variant>

#include "Utilities/Autodiff/Autodiff.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
std::optional<DirectionalFields<GeodesicRates<double>>> compact_kerr_beam_rates(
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
  GeodesicRates<double> center{};
  std::array<GeodesicRates<double>, 2> slopes{};
  // H, l, spatial gradient of H and spatial gradient of l.
  std::array<double, 1 + 3 + 3 + 9> primals{};
  for (size_t a = 0; a < 2; ++a) {
    tnsr::I<autodiff::dual, 3> position{};
    tnsr::i<autodiff::dual, 3> p{};
    for (size_t i = 0; i < 3; ++i) {
      position.get(i) = x.get(i);
      p.get(i) = momentum.get(i);
      autodiff::seed<1>(position.get(i), gsl::at(directions, a).get(i));
      autodiff::seed<1>(p.get(i), gsl::at(momentum_seeds, a).get(i));
    }
    size_t index = 0;
    const auto check = [&](const autodiff::dual& value) {
      auto& primal = gsl::at(primals, index++);
      if (a == 0) {
        primal = autodiff::val(value);
      }
      return std::isfinite(primal) and primal == autodiff::val(value) and
             std::isfinite(autodiff::derivative<1>(value));
    };
    const auto rates = detail::compact_kerr_rates(hole, position, p, check);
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
