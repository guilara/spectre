// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"

namespace ray_tracing::screen {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenPolicy",
                  "[Unit][ParallelAlgorithms]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Patch p{};
  p.has_h = true;
  p.has_ct = true;
  const auto gate = [&](double eta, double lim) {
    return classify_v1(p, 4 * eta, nan, lim, false, false, 1).decision.mask;
  };
  CHECK(gate(std::nextafter(2.5e-15, 0.), 1) == -1);
  CHECK(gate(2.5e-15, 1) == -1);
  CHECK(gate(std::nextafter(2.5e-15, 1.), 1) == 1);
  CHECK(gate(1.e-12, std::nextafter(1.e-10, 0.)) == -1);
  CHECK(gate(1.e-12, 1.e-10) == -1);
  CHECK(gate(1.e-12, std::nextafter(1.e-10, 1.)) == 1);
  CHECK(gate(.1, 1) == -1);
  CHECK(gate(std::nextafter(.1, 0.), 1) == 1);
  CHECK(gate(std::nextafter(.1, 1.), 1) == -1);
  CHECK(gate(nan, 1) == -1);
  CHECK(classify_v1(p, nan, .04, 1, false, false, 1).decision.mask == 1);
  p.travel = std::nextafter(std::numbers::pi, 4.);
  CHECK(gate(.01, 1) == -1);
  p.travel = std::numbers::pi;
  CHECK(gate(.01, 1) == -1);
  p.travel = std::nextafter(std::numbers::pi, 0.);
  CHECK(gate(.01, 1) == 1);

  CHECK_FALSE(classify_v1(p, .04, 0, 0, false, false, 1).eligible);
  CHECK_FALSE(classify_v1(p, .04, 0, 1, true, false, 1).eligible);
  CHECK(classify_v1(p, .04, 0, 1, false, false, 10).decision.mask == -1);
  p.mixed = true;
  CHECK_FALSE(classify_v1(p, .04, 0, 1, false, false, 1).eligible);
  p.mixed = false;
  p.travel = nan;
  CHECK_FALSE(classify_v1(p, .04, 0, 1, false, false, 1).eligible);
  const auto queue =
      fallback("flat", {3, 5, 3}, {{1, 1}, {2, 2}, {1, 1}},
               {Decision::Conflict, Decision::Sky, Decision::Conflict});
  CHECK(queue.requests.size() == 1);
  CHECK(queue.scatter == std::vector<size_t>{0, absent, 0});
  CHECK_THROWS_WITH(
      fallback("flat", {7, 7}, {{1, 1}, {1, 1}},
               {Decision::Missing, Decision::Conflict}),
      "Invalid screen geometry, identity or input: inconsistent coordinates "
      "or decisions for key 7");
  CHECK_THROWS_AS(fallback("flat", {1, 1}, {{1, 1}, {2, 1}},
                           {Decision::Missing, Decision::Missing}),
                  std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
