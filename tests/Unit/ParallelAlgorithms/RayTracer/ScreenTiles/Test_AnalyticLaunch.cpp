// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PhysicalFrame.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenLaunchBounds",
                  "[Unit][Parallel]") {
  using ray_tracing::screen::diffuse::Kind;
  // event_pixel must reject both out-of-range keys before camera setup.
  const ray_tracing::ObserverState unused{};
  ray_tracing::EventDispatch monitor(false);
  const auto before = screen_tiles::launch_counts();
  const auto error = Catch::Matchers::ContainsSubstring(
      "Invalid screen geometry, identity or input");
  CHECK_THROWS_WITH(
      screen_tiles::analytic_launch(unused, 0., Kind::Center, 256 * 128),
      error);
  CHECK_THROWS_WITH(
      screen_tiles::analytic_launch(unused, 0., Kind::Direct, 8 * 256 * 128),
      error);
  screen_tiles::PhysicalFrame f{};
  f.width = 2;
  f.height = 1;
  f.horizontal = 90.;
  f.margin = true;
  CHECK_THROWS_WITH(
      screen_tiles::analytic_launch(f, Kind::Direct, 16),
      Catch::Matchers::ContainsSubstring("Ineligible perspective"));
  CHECK_THROWS_AS(screen_tiles::analytic_launch(f, Kind::Center, 30),
                  std::out_of_range);
  CHECK_THROWS_AS(screen_tiles::analytic_launch(f, Kind::Direct, 240),
                  std::out_of_range);
  CHECK_THROWS_AS(screen_tiles::analytic_launch(f, static_cast<Kind>(9), 0),
                  std::invalid_argument);
  CHECK(monitor.start == 0.);
  CHECK(monitor.end == 0.);
  const auto after = screen_tiles::launch_counts();
  CHECK(after.primary == before.primary);
  CHECK(after.ordinary == before.ordinary);
}
