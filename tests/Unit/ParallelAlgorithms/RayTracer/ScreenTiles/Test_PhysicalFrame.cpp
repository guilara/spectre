// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PhysicalFrame.hpp"
#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.PhysicalFrame",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  PhysicalFrame f{};
  f.event.position = {10., 0., 0.};
  CHECK(orbit_velocity(f, true)[1] == approx(1. / sqrt(10.)));
  CHECK(orbit_velocity(f, false)[1] < 0.);
  orient(f, {0., 0., 0.}, {0., 0., 1.}, {});
  const auto first = initial_data(f, 0);
  CHECK(first[0] == 0.);
  CHECK(first[11] > 0.);
  auto other = f;
  other.width *= 2;
  CHECK(other.trajectory() == f.trajectory());
  CHECK(other.sampling() != f.sampling());
  CHECK(other.decision(0) != other.decision(1));
  other = f;
  other.absolute *= 2;
  CHECK(other.trajectory() != f.trajectory());
  other = f;
  other.event.position[2] = 1.;
  CHECK_THROWS_AS(orbit_velocity(other, true), std::invalid_argument);
  other = f;
  other.spin = 1.;
  CHECK_THROWS_AS(orbit_velocity(other, true), std::invalid_argument);
  other = f;
  other.event.right[2] *= -1.;
  CHECK_THROWS_AS(initial_data(other, 0), std::invalid_argument);
  for (size_t h : {4096ul, 4097ul, 16384ul}) {
    f.width = 4096;
    f.height = h;
    const auto n = f.width * f.height;
    using namespace ray_tracing::screen;
    C8 grid{f.width, h, true, 0.};
    SphericalFilter filter(f.width, h, false);
    CHECK(filter.positions().empty());
    CHECK(fold_spherical(grid, {-1., .5})[0] == 4095.);
    CHECK(fold_spherical(grid, {0., -.5})[0] == 2048.);
    CHECK(fold_spherical(grid, {0., h + .5})[1] == h - .5);
    for (auto p : {0UL, 31UL, 32UL, n - 1}) {
      for (auto tap : filter.occurrences(p))
        CHECK(tap.key < 8 * n);
      const auto xy = grid.position(8 * p);
      const auto node = initial_data(f, n + 8 * p);
      CHECK(node[0] == xy[0] - .5);
      CHECK(node[1] == xy[1] - .5);
    }
    auto last = initial_data(f, 9 * n - 1);
    CHECK(last[0] >= f.width - 1.5);
    CHECK(last[1] >= h - 1.5);
    CHECK_THROWS_AS(initial_data(f, 9 * n), std::invalid_argument);
  }
  Config c{f.width, f.height, 32, f.decision(0), 1, 1, 0,
           0,       512,      0,  500000000000,  6, 0, 0};
  c.direct = DirectBudget::parse("CountV1 Absolute 0");
  c.snapshot.frame = std::make_shared<const PhysicalFrame>(f);
  CHECK(serialize_and_deserialize(c) == c);
  CHECK(c.placement(2, {0}) == Ids{1});
  CHECK(Controller{}.begin(c, 2, 1, {0}).empty());
  CHECK(FramePlan::read(c).population() == f.width * f.height);
  {
    ray_tracing::EventDispatch guard(false);
    guard.start = -1.;
    Record record{};
    CHECK_THROWS_AS(solve_member(FramePlan::read(c), 0, 1, 0, 0, record),
                    std::invalid_argument);
    CHECK(record.state == Record::State::Pending);
    CHECK(guard.end == 0.);
  }
  c.frame++;
  CHECK_THROWS_AS(c.validate(1, true), std::invalid_argument);
}
