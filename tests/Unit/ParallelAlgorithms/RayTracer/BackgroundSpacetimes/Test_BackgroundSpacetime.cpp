// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <limits>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BackgroundSpacetime",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  BackgroundSpacetime& bg = flat;
  bg.initialize({-1., 2.});
  const auto copy = bg.get_clone();
  copy->initialize({4., 8.});
  const double inf = std::numeric_limits<double>::infinity();
  CHECK(bg.time_bounds()[0] == -inf);
  CHECK(bg.time_bounds()[1] == inf);
  CHECK(copy->time_bounds() == bg.time_bounds());
}
}  // namespace
}  // namespace ray_tracing
