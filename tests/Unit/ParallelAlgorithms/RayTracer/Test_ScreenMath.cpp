// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <limits>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen::detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenMath",
                  "[Unit][ParallelAlgorithms]") {
  const Vector x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1};
  const Basis axes{x, y};
  CHECK(dot(x, y) == 0.);
  CHECK(cross(y, x) == Vector{{0, 0, -1}});
  CHECK(scale(x, -2) == Vector{{-2, 0, 0}});
  CHECK(add(x, y) == Vector{{1, 1, 0}});
  CHECK(length({3, 4, 0}) == 5.);
  CHECK(project({1, 2, 3}, z) == Vector{{1, 2, 0}});
  CHECK(unit({0, 3, 0}) == y);
  CHECK(angle(x, y) == approx(std::numbers::pi / 2));
  CHECK(angle(x, {-1, 0, 0}) == approx(std::numbers::pi));
  CHECK(delta({1, 2}, {3, 1}) == Point{{-2, 1}});
  CHECK(det({1, 2}, {4, 3}) == -5.);
  CHECK(combine(axes, {2, 3}) == Vector{{2, 3, 0}});
  CHECK(components(axes, {2, 3, 4}) == Point{{2, 3}});
  CHECK_THROWS_AS(unit({}), std::invalid_argument);
  CHECK_THROWS_WITH(unit({}),
                    "Invalid screen geometry, identity or input: expected "
                    "positive finite vector length, got 0.000000");
  CHECK_THROWS_AS(unit({0, 0, std::numeric_limits<double>::infinity()}),
                  std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen::detail
