// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <type_traits>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "Helpers/DataStructures/DataBox/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/Tags.hpp"

namespace ray_tracing {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Tags",
                  "[Unit][ParallelAlgorithms]") {
  TestHelpers::db::test_simple_tag<Tags::Position<double>>("Position");
  TestHelpers::db::test_simple_tag<Tags::Momentum<double>>("Momentum");
  TestHelpers::db::test_simple_tag<Tags::Redshift<double>>("Redshift");
  TestHelpers::db::test_simple_tag<Tags::IntegrationTime>("IntegrationTime");
  static_assert(
      std::is_same_v<Tags::Position<double>::type, tnsr::I<double, 3>>);
  static_assert(
      std::is_same_v<Tags::Momentum<double>::type, tnsr::i<double, 3>>);
  static_assert(std::is_same_v<Tags::Redshift<double>::type, Scalar<double>>);
  static_assert(std::is_same_v<Tags::IntegrationTime::type, double>);
}
}  // namespace
}  // namespace ray_tracing
