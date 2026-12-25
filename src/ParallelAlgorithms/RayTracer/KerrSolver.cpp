// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include <cmath>
#include <stdexcept>
#include <typeinfo>
#include <variant>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/RayTracing/CompactKerrBeamRates.hpp"
#include "PointwiseFunctions/RayTracing/InternalKerrBeamRates.hpp"

namespace ray_tracing {
bool kerr_beam_method_available(const KerrBeamMethod method) {
#ifdef SPECTRE_AUTODIFF
  if (method == KerrBeamMethod::DirectionalAD) {
    return true;
  }
#endif
  return method == KerrBeamMethod::Internal;
}
}  // namespace ray_tracing

namespace ray_tracing::RayTracer_detail {
ResolvedSolver resolve_solver(const BackgroundSpacetime& background,
                              const TraceOptions& options, const bool beam) {
  const auto& solver = options.solver;
  ResolvedSolver result{};
  const bool compact = solver.backend == RayBackend::CompactKerr;
  if (!compact && solver.backend != RayBackend::Legacy)
    throw std::invalid_argument("Unknown ray backend");
  if (solver.beam_method != KerrBeamMethod::DirectionalAD and
      (not compact or solver.beam_method != KerrBeamMethod::Internal)) {
    throw std::invalid_argument(
        "Internal beam differentiation requires CompactKerr");
  }
  if (!compact && !solver.physical)
    return result;
  const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
  if (!positive(options.abs_tol) || !positive(options.rel_tol))
    throw std::invalid_argument("Expected positive finite central tolerances");
  using Kerr = WrappedGr<gr::Solutions::KerrSchild>;
  double mass = 0.;
  if (typeid(background) == typeid(Kerr)) {
    const auto& s = static_cast<const Kerr&>(background).wrapped_solution();
    mass = s.mass();
    if (compact) {
      if (s.boost_velocity() != std::array<double, 3>{})
        throw std::invalid_argument(
            "Compact Kerr requires zero background boost");
      result.hole = KerrSchild{mass, s.dimensionless_spin(), s.center()};
    }
  } else if (compact) {
    if (typeid(background) != typeid(WrappedGr<gr::Solutions::Minkowski<3>>))
      throw std::invalid_argument(
          "Compact Kerr requires KerrSchild or Minkowski");
    result.hole = KerrSchild{0., {}, {}};
  }
  if (compact && !result.hole->valid())
    throw std::invalid_argument("Invalid compact Kerr parameters");
  if (compact and beam and not kerr_beam_method_available(solver.beam_method)) {
    throw std::invalid_argument(
        "Compact Kerr beams require SPECTRE_AUTODIFF for DirectionalAD");
  }
  if (solver.physical) {
    result.length = solver.physical->length.value_or(mass);
    if (!positive(result.length))
      throw std::invalid_argument(
          "Physical error control requires a positive finite length (explicit "
          "for flat space)");
    if (beam) {
      const auto pair = solver.physical->angular_tolerances.value_or(
          std::array<double, 2>{{options.abs_tol, options.rel_tol}});
      result.angular_abs = pair[0];
      result.angular_rel = pair[1];
      if (!positive(pair[0]) || !positive(pair[1]))
        throw std::invalid_argument(
            "Expected positive finite angular tolerances");
    }
  }
  return result;
}
namespace {
template <size_t N>
void store_rate(std::array<double, N>& out, size_t j,
                const GeodesicRates<double>& rates, double scale) {
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(out, j + i) = rates.position.get(i) * scale;
    gsl::at(out, j + 3 + i) = rates.momentum.get(i);
  }
  gsl::at(out, j + 6) = rates.log_energy;
}
}  // namespace
void KerrEquation::operator()(const Vars& y, Vars& dy, double) const {
  const auto rates = compact_kerr_geodesic_rates(
      hole, tnsr::I<double, 3>{{{y[0], y[1], y[2]}}},
      tnsr::i<double, 3>{{{y[3], y[4], y[5]}}});
  if (!rates)
    throw BackgroundUnavailable{};
  store_rate(dy, 0, *rates, 1.);
}
void KerrEquation::operator()(const BeamVars& y, BeamVars& dy, double) const {
  auto evaluate = &internal_kerr_beam_rates;
  if (method != KerrBeamMethod::Internal) {
#ifdef SPECTRE_AUTODIFF
    evaluate = &compact_kerr_beam_rates;
#else
    throw std::invalid_argument(
        "Compact Kerr beams require SPECTRE_AUTODIFF or explicit Internal "
        "differentiation");
#endif
  }
  SpatialDirections dx{};
  std::array<tnsr::i<double, 3>, 2> dp{};
  for (size_t a = 0; a < 2; ++a)
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(dx, a).get(i) = storage_length * gsl::at(y, 7 + 7 * a + i);
      gsl::at(dp, a).get(i) = gsl::at(y, 10 + 7 * a + i);
    }
  const auto rates = evaluate(hole, tnsr::I<double, 3>{{{y[0], y[1], y[2]}}},
                              tnsr::i<double, 3>{{{y[3], y[4], y[5]}}}, dx, dp);
  if (!rates)
    throw BackgroundUnavailable{};
  if (rates->derivatives.index() != 0)
    throw BeamSideUnavailable{};
  store_rate(dy, 0, rates->center, 1.);
  for (size_t a = 0; a < 2; ++a)
    store_rate(dy, 7 + 7 * a, gsl::at(std::get<0>(rates->derivatives), a),
               1. / storage_length);
}
}  // namespace ray_tracing::RayTracer_detail
