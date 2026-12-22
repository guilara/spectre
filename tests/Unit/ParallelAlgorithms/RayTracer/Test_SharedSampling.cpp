// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace ray_tracing::screen {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.SharedSampling",
                  "[Unit][ParallelAlgorithms]") {
  const C8 grid{4096, 3072, false, .5 / std::tan(std::numbers::pi / 3)};
  CHECK(grid.position(0) == Point{{.742712159641087, .9687099799048156}});
  CHECK(grid.position(grid.size() - 1) ==
        Point{{4095 + .8499513317365199, 3071 + .25536827091127634}});
  CHECK(grid.positions(8, 0).empty());
  CHECK_THROWS_AS(grid.position(grid.size()), std::out_of_range);
  CHECK_THROWS_AS(grid.positions(grid.size(), 1), std::invalid_argument);
  const C8 bad{4096, 4097, false, .5};
  CHECK_THROWS_AS(bad.size(), std::invalid_argument);
  const LaunchEncoder enc{{4096, 2048, true, 0.}, "frame", "roll"};
  const auto l = enc.encode({0, 4096 * 1024 * 8, 0});
  CHECK(l[0].rolled);
  CHECK_FALSE(l[1].rolled);
  CHECK(l[2].offset == l[0].offset);
  CHECK_THROWS_AS(enc.encode({enc.grid.size()}), std::out_of_range);

  const C8 tiny{1, 3, true, 0.};
  CHECK(tiny.solid_angle(0, 0) ==
        approx(std::numbers::pi * std::numbers::pi / 3));
  CHECK(tiny.solid_angle(0, 1) ==
        approx(2 * std::numbers::pi * std::numbers::pi / 3));
  CHECK_THROWS_AS(tiny.solid_angle(1, 0), std::out_of_range);
  CHECK_THROWS_AS(tiny.positions(0, 1, 0), std::invalid_argument);
  CHECK(enc.identity(true) == "roll");
  CHECK(enc.identity(false) == "frame");
  const LaunchEncoder same{tiny, "frame", "frame"};
  CHECK_THROWS_AS(same.identity(true), std::invalid_argument);
  const LaunchEncoder open{grid, "frame", ""};
  CHECK_THROWS_AS(open.identity(true), std::invalid_argument);
  CHECK_THROWS_AS(open.encode({}, 0), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
