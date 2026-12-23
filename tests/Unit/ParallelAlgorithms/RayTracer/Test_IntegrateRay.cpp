// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <boost/numeric/odeint/util/odeint_error.hpp>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.IntegrateRay",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  CHECK(is_recoverable(std::runtime_error("local")));
  CHECK(is_recoverable(boost::numeric::odeint::step_adjustment_error("step")));
  CHECK_FALSE(is_recoverable(std::overflow_error("invariant")));
  const Vars state{2., -3., 4., .6, -.8, 0., 17.};
  std::vector<size_t> order{};
  const auto rhs = geodesic_rhs(flat, state, 1., make_not_null(&order));
  REQUIRE(rhs.has_value());
  CHECK(*rhs == Vars{{.6, -.8, 0., 0., 0., 0., 0.}});
  std::array<std::vector<size_t>, 2> sides{};
  const StencilOptions stencil{2., .125, 0};
  const auto rate =
      numerical_column_rates(flat, state, {0., 0., 0., 0., 0., 1., 0.}, 1.,
                             stencil, make_not_null(&sides));
  REQUIRE(rate.has_value());
  CHECK(*rate == Vars{{0., 0., 1., 0., 0., 0., 0.}});
  const auto energy =
      numerical_column_rates(flat, state, {0., 0., 0., 0., 0., 0., 3.}, 1.,
                             stencil, make_not_null(&sides));
  REQUIRE(energy.has_value());
  CHECK(*energy == Vars{});
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.DenseEvents",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  // The affine solution has zero local truncation error. Choose the
  // initial step larger than the interval so both events share a step.
  TraceOptions options{};
  options.abs_tol = 4.;
  options.escape_radius = .25;
  options.num_output_steps = 5;
  RayTraces history("straight", 1, 5);
  for (double sign : {-1., 1.}) {
    for (double energy : {0., 6.}) {
      Vars state{0., 0., 0., 1., 0., 0., energy};
      CrossingSearch search{
          .radius = .625, .grazing_tolerance = 1.e-12, .num_samples = 4};
      const auto status =
          integrate_ray(make_not_null(&state), 3., sign, flat, options, history,
                        0, make_not_null(&search));
      for (size_t i = 0; i < 5; ++i) {
        CHECK(history(0, i, 0) == approx(sign * i / 4.));
        CHECK(history(0, i, 6) == approx(energy));
      }
      if (energy > 5.) {
        CHECK(status == RayStatus::Captured);
        CHECK_FALSE(search.time.has_value());
      } else {
        CHECK(status == RayStatus::Escaped);
        REQUIRE(search.time.has_value());
        CHECK(*search.time == approx(3. + sign * .625));
        CHECK(state[0] == approx(sign * .625));
        CHECK_FALSE(search.grazing);
      }
    }
  }
  Vars state{0., 0., 0., 1., 0., 0., 0.};
  CrossingSearch distant{.radius = 2., .grazing_tolerance = 1.e-12};
  CHECK(integrate_ray(make_not_null(&state), 0., 1., flat, options, history, 0,
                      make_not_null(&distant)) == RayStatus::Escaped);
  CHECK_FALSE(distant.time.has_value());
  options.escape_radius.reset();
  CHECK(integrate_ray(make_not_null(&state), 1., .125, flat, options, history,
                      0) == RayStatus::TimeLimitReached);
  CHECK(state[0] == approx(1.125));
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
