// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

namespace ray_tracing::screen {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.SphericalFilter",
                  "[Unit][ParallelAlgorithms]") {
  const C8 grid{8, 4, true, 0.};
  CHECK_THROWS_AS(SphericalFilter(7, 4), std::invalid_argument);
  CHECK_THROWS_AS(fold_spherical({8, 4, false, 1.}, {0, 0}),
                  std::invalid_argument);
  CHECK(fold_spherical(grid, {-1., -.25}) == Point{3., .25});
  CHECK(fold_spherical(grid, {8., 4.25}) == Point{4., 3.75});
  CHECK(fold_spherical(grid, {8., 8.25}) == Point{0., .25});
  CHECK_FALSE(std::signbit(fold_spherical(grid, {-0., -0.})[0]));
  const SphericalFilter s(8, 4);
  CHECK(s.direction({8, 4}) == Vector{0, 0, -1});
  CHECK(s.direction({-1, 0}) == Vector{0, 0, 1});
  double sum = 0;
  for (size_t i = 0; i < 32; ++i)
    sum += s.area(i);
  CHECK(std::abs(sum - 4 * std::numbers::pi) < 1.e-12);
  CHECK_THROWS_AS(s.area(32), std::invalid_argument);
  CHECK(s.positions() == grid.positions(0, 256));
  const std::vector<double> ones(256, 1.);
  CHECK(s.average(0, 32, ones, 1) == std::vector<double>(32, 1.));
  CHECK(s.average(32, 0, ones, 1).empty());
  CHECK_THROWS_AS(s.average(1, 32, ones, 1), std::invalid_argument);
  const Vector n{0, 1, 0};
  const Basis axes{{{1, 0, 0}, {0, 0, -1}}};
  const Basis flip{{{-1, 0, 0}, {0, 0, -1}}};
  CHECK(predict_spherical(n, n, axes, n, axes).sky == n);
  const auto p =
      predict_spherical(n, {std::sin(.2), std::cos(.2), 0}, axes, n, flip);
  CHECK(p.excursion == approx(.2));
  CHECK(p.sky[0] == approx(-.2 / std::sqrt(1.04)));
  CHECK_THROWS_AS(predict_spherical(n, {0, -1, 0}, axes, n, axes),
                  std::invalid_argument);
}
}  // namespace ray_tracing::screen
