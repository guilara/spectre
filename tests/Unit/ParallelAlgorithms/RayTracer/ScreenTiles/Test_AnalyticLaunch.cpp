// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenLaunchBounds",
                  "[Unit][Parallel]") {
  using ray_tracing::screen::diffuse::Kind;
  // event_pixel must reject both out-of-range keys before camera setup.
  const ray_tracing::ObserverState unused{};
  ray_tracing::EventDispatch monitor(false);
  const auto error = Catch::Matchers::ContainsSubstring(
      "Invalid screen geometry, identity or input");
  CHECK_THROWS_WITH(
      screen_tiles::analytic_launch(unused, 0., Kind::Center, 256 * 128),
      error);
  CHECK_THROWS_WITH(
      screen_tiles::analytic_launch(unused, 0., Kind::Direct, 8 * 256 * 128),
      error);
  CHECK(monitor.start == 0.);
  CHECK(monitor.end == 0.);
}
