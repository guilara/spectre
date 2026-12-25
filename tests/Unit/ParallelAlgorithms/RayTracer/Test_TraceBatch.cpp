// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TraceBatch",
                  "[Unit][ParallelAlgorithms]") {
  constexpr size_t limit =
      std::numeric_limits<std::ptrdiff_t>::max() / (7 * sizeof(double));
  CHECK(checked_rows(limit, 1) == limit);
  CHECK(checked_rows(0, limit) == 0);
  CHECK_THROWS_AS(checked_rows(limit + 1), std::overflow_error);
  CHECK_THROWS_AS(checked_rows(0, limit + 1), std::overflow_error);
  CHECK_THROWS_AS(checked_rows(limit, 2), std::overflow_error);
  CHECK(table_index(0, "Rank") == 0.0);
  CHECK_THROWS_AS(table_index(1ULL << 53, "Rank"), std::invalid_argument);
  const Camera camera{{0., 0., 0.},
                      {1., 0., 0.},
                      {0., 0., 1.},
                      PerspectiveProjection{{60., 60.}},
                      {3, 3},
                      true,
                      0.,
                      0.,
                      1,
                      100.};
  const Camera screen{{0., 0., 0.},
                      {1., 0., 0.},
                      {0., 0., 1.},
                      OrthographicProjection{{1., 2.}},
                      {3, 3},
                      true,
                      0.,
                      0.,
                      1,
                      100.};
  CHECK_THROWS_AS(validate_crossing(screen, 0, LightBeamOptions{}),
                  std::invalid_argument);
  const RaySource& source = camera;
  with_scene<tmpl::list<Camera>>(source, [](const auto& scene) {
    CHECK((std::is_same_v<std::decay_t<decltype(scene)>, Camera>));
  });
  with_scene<tmpl::list<>>(source, [](const auto& scene) {
    CHECK((std::is_same_v<std::decay_t<decltype(scene)>, RaySource>));
  });
  CHECK_THROWS_AS(validate_crossing(camera, 1, LightBeamOptions{}),
                  std::invalid_argument);
  TraceOptions options{};
  options.abs_tol = 0.;
  CHECK_THROWS_AS(validate_options(options), std::invalid_argument);
  std::array<size_t, 3> rows{};
  CHECK_THROWS_AS(trace_on_host("Test join", rows.size(),
                                [&](const size_t i) {
                                  rows.at(i) = i + 1;
                                  if (i == 1) {
                                    throw std::logic_error("transport");
                                  }
                                }),
                  std::logic_error);
  CHECK(rows == std::array<size_t, 3>{{1, 2, 3}});
  CHECK(pixel_index(BeamSample{11, {.25, -.5}, 7}, 4) ==
        std::array<double, 2>{{3.25, 1.5}});
  CHECK(pixel_index(BeamSample{0, {-.5, .125}}, 1) ==
        std::array<double, 2>{{-.5, .125}});
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
