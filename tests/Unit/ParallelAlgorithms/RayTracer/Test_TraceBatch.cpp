// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>

#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TraceBatch",
                  "[Unit][ParallelAlgorithms]") {
  CHECK(pixel_index(BeamSample{11, {.25, -.5}, 7}, 4) ==
        std::array<double, 2>{{3.25, 1.5}});
  CHECK(pixel_index(BeamSample{0, {-.5, .125}}, 1) ==
        std::array<double, 2>{{-.5, .125}});
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
