// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <stdexcept>
#include <type_traits>

#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TraceBatch",
                  "[Unit][ParallelAlgorithms]") {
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
