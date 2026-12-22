// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <memory>
#include <string>

#include "Framework/TestCreation.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Factory.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {
namespace {
struct Metavariables {
  struct factory_creation
      : tt::ConformsTo<Options::protocols::FactoryCreation> {
    using factory_classes = tmpl::map<tmpl::pair<RaySource, all_ray_sources>>;
  };
};

SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.Factory",
                  "[Unit][ParallelAlgorithms]") {
  const auto create = [](const std::string& options) {
    return TestHelpers::test_creation<std::unique_ptr<RaySource>,
                                      Metavariables>(options);
  };
  const auto camera = create(R"(Camera:
  Position: [30, 0, 0]
  Focus: [0, 0, 0]
  Up: [0, 0, 1]
  Projection:
    Perspective:
      OpeningAngle: [60.0, 40.0]
  Resolution: [3, 5]
  CenterRays: false
  StartTime: 1.5
  Interval: 2.0
  NumFrames: 10
  IntegrationTime: 100.0
  OnlyUpperHalf: false
  Velocity: [0, 0, 0])");
  REQUIRE(dynamic_cast<const Camera*>(camera.get()) != nullptr);
  CHECK(camera->num_frames() == 10);
  CHECK(camera->num_rays(0) == 15);
}
}  // namespace
}  // namespace ray_tracing
