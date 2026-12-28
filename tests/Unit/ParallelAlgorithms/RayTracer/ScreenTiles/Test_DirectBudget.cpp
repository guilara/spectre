// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <limits>
#include <stdexcept>
#include <string>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/DirectBudget.hpp"

namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.DirectBudget",
                  "[Unit][Parallel]") {
  using B = screen_tiles::DirectBudget;
  constexpr auto high = std::numeric_limits<size_t>::max();
  CHECK(B::parse("Legacy").limit(high) == high);
  CHECK(B::parse("CountV1 Absolute 0").limit(high) == 0);
  CHECK(B::parse("CountV1 Fraction 1 1").limit(high) == high);
  CHECK(B::parse("CountV1 Fraction 1 10").limit(402653184) == 40265318);
  CHECK((B{B::Kind::Fraction, high - 1, high}.limit(high - 1)) == high - 2);
  CHECK((B{B::Kind::Fraction, high, high}.limit(high)) == high);
  CHECK_THROWS_AS((B{B::Kind::Legacy, 1}.limit(10)), std::invalid_argument);
  for (auto text :
       {"", "CountV2 Absolute 1", "CountV1 Absolute 1 2", "CountV1 Absolute -1",
        "CountV1 Absolute 1.0", "CountV1 Fraction 1",
        "CountV1 Absolute 18446744073709551616", "CountV1 Fraction 1 0",
        "CountV1 Fraction 3 2", "CountV1 Absolute 0 Fraction 1 2"})
    CHECK_THROWS_AS(B::parse(text), std::invalid_argument);
  const auto b = B::parse("CountV1 Absolute 9");
  CHECK_THROWS_AS(b.limit(8), std::invalid_argument);
  b.check_request(10, 9);
  CHECK_THROWS_WITH(b.check_request(10, 10), Catch::Matchers::ContainsSubstring(
                                                 "exceed DirectBudget 9"));
}
}  // namespace
