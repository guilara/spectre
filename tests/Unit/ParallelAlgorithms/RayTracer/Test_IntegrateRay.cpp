// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.IntegrateRay",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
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
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
