// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace ray_tracing::screen {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.SharedSampling",
                  "[Unit][ParallelAlgorithms]") {
  // Independent binary64 values from the original SciPy/NumPy sampler.
  const C8 odd{7, 5, false, .5};
  CHECK(odd.position(7) == Point{{0x1.1ebbadb2p-1, 0x1.73228708p-2}});
  CHECK(odd.position(8) == Point{{0x1.4212c106p+0, 0x1.bb7be56p-4}});
  CHECK(odd.position(129) == Point{{0x1.22b3699dp+1, 0x1.037c8519p+1}});
  const C8 extended{8192, 8192, true, 0.};
  constexpr size_t boundary = 8UL << 24;
  CHECK(extended.position(boundary - 8) ==
        Point{{8191. + 48934162 * 0x1p-32, 2047. + 1332950176 * 0x1p-32}});
  CHECK(extended.position(boundary) ==
        Point{{1229694700 * 0x1p-32, 2048. + 416387681 * 0x1p-32}});
  CHECK(extended.position(boundary + 8) ==
        Point{{1. + 3668569571 * 0x1p-32, 2048. + 1080740467 * 0x1p-32}});
  CHECK(extended.position(extended.size() - 8) ==
        Point{{8191. + 2599007644. * 0x1p-32, 8191. + 4151719313. * 0x1p-32}});
  CHECK_THROWS_AS((C8{8192, 8193, true, 0.}.size()), std::invalid_argument);
  CHECK_THROWS_AS((C8{1, 1 + (1UL << 24), true, 0.}.size()),
                  std::invalid_argument);
  const C8 portrait{1, 1UL << 24, true, 0.};
  CHECK(portrait.size() == 1UL << 27);
  CHECK(portrait.position(134217727) ==
        Point{{0x1.9ca8ccf8p-3, 0x1.ffffffc88debep+23}});
  CHECK(portrait.positions(portrait.size(), 0).empty());
  CHECK_THROWS_AS(portrait.position(std::numeric_limits<uint64_t>::max()),
                  std::out_of_range);
  const C8 huge{std::numeric_limits<size_t>::max(), 2, true, 0.};
  CHECK_THROWS_AS(huge.size(), std::invalid_argument);
  const C8 empty{7, 0, true, 0.};
  CHECK_THROWS_AS(empty.size(), std::invalid_argument);
  const auto all = odd.positions(0, odd.size());
  const auto tail = odd.positions(53, odd.size() - 53, 2);
  REQUIRE(tail.size() == odd.size() - 53);
  for (size_t i = 0; i < tail.size(); ++i) {
    CHECK(tail[i] == all[i + 53]);
  }
  const LaunchEncoder unsupported{odd, "frame", ""};
  CHECK_THROWS_AS(unsupported.encode({0}), std::invalid_argument);

  const C8 grid{4096, 3072, false, .5 / std::tan(std::numbers::pi / 3)};
  CHECK(grid.position(0) == Point{{.742712159641087, .9687099799048156}});
  CHECK(grid.position(grid.size() - 1) ==
        Point{{4095 + .8499513317365199, 3071 + .25536827091127634}});
  CHECK(grid.positions(8, 0).empty());
  CHECK_THROWS_AS(grid.position(grid.size()), std::out_of_range);
  CHECK_THROWS_AS(grid.positions(grid.size(), 1), std::invalid_argument);
  const C8 larger{4096, 4097, false, .5};
  CHECK(larger.size() == 8UL * 4096 * 4097);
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
  // Archived perspective and rolled panorama parent coordinates.
  const auto flat = open.encode({43523682}).at(0);
  CHECK(flat.parent == 5278);
  CHECK_FALSE(flat.rolled);
  CHECK(flat.offset == Point{{-0x1.f0717ddb8p-4, 0x1.384a35d4p-6}});
  const auto polar = enc.encode({3}).at(0);
  CHECK(polar.parent == 16447);
  CHECK(polar.rolled);
  CHECK(polar.offset == Point{{0x1.fe49cdc2082p-2, -0x1.ffff591b3e2p-2}});
  CHECK_THROWS_AS(open.identity(true), std::invalid_argument);
  CHECK_THROWS_AS(open.encode({}, 0), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
