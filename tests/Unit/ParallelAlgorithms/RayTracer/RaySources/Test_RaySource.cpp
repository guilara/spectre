// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>

#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/RaySource.hpp"
#include "Utilities/Serialization/Serialize.hpp"

namespace ray_tracing {
namespace {
SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.RaySource",
                  "[Unit][ParallelAlgorithms]") {
  const Camera camera{{1., 2., 3.},
                      {2., 2., 3.},
                      {0., 0., 1.},
                      SphericalProjection{{270., 120.}},
                      {5, 3},
                      true,
                      2.,
                      .5,
                      4,
                      7.,
                      true};
  Camera migrated{static_cast<CkMigrateMessage*>(nullptr)};
  serialize_and_deserialize(make_not_null(&migrated), camera);
  const RaySource& source = migrated;
  const auto clone = source.get_clone();
  CHECK(clone->num_rays(2) == 10);
  CHECK(clone->num_frames() == 4);
  CHECK(clone->time_bounds(2) == std::array<double, 2>{{-4., 3.}});
  CHECK(migrated == camera);
}
}  // namespace
}  // namespace ray_tracing
