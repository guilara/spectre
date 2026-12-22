// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <memory>
#include <string>

#include "Framework/TestCreation.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {
namespace {
struct Metavariables {
  struct factory_creation
      : tt::ConformsTo<Options::protocols::FactoryCreation> {
    using factory_classes =
        tmpl::map<tmpl::pair<BackgroundSpacetime, all_background_spacetimes>>;
  };
};

SPECTRE_TEST_CASE("Unit.RayTracer.BackgroundSpacetimes.Factory",
                  "[Unit][ParallelAlgorithms]") {
  const auto create = [](const std::string& options) {
    return TestHelpers::test_creation<std::unique_ptr<BackgroundSpacetime>,
                                      Metavariables>(options);
  };
  const auto flat = create("Minkowski");
  using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;
  CHECK(dynamic_cast<const Flat*>(flat.get()) != nullptr);
  const auto kerr = create(R"(KerrSchild:
  Mass: 2.0
  Spin: [0.0, 0.0, 0.5]
  Center: [1.0, 0.0, 0.0]
  Velocity: [0.0, 0.0, 0.0])");
  using Kerr = WrappedGr<gr::Solutions::KerrSchild>;
  CHECK(dynamic_cast<const Kerr&>(*kerr).wrapped_solution().mass() == 2.);
  // A fixed observation is loaded only on initialization.
  const auto numeric = create(R"(NumericData:
  FileGlob: unused.h5
  SubfileName: VolumeData
  ObservationStep: -1
  Verbosity: Silent)");
  CHECK(dynamic_cast<const NumericData*>(numeric.get()) != nullptr);
}
}  // namespace
}  // namespace ray_tracing
