// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <limits>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Admission",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  constexpr auto regen = StencilPolicy::Regenerate;
  constexpr auto radix = StorageModel::Radix;
  const auto plan = plan_storage(8192, 6144, 32, 70, 2, regen, radix);
  CHECK(plan.tiles == 49152);
  CHECK(plan.slots == 68);
  CHECK(plan.max_taps == 10066329600UL);
  CHECK(plan.output_bytes == 61203283968UL);
  CHECK(plan.required() <
        plan_storage(8192, 6144, 32, 70, 2, StencilPolicy::Retain, radix)
            .required());
  const auto tenth = DirectBudget::parse("CountV1 Fraction 1 10");
  const auto limited =
      plan_storage(8192, 6144, 32, 70, 2, regen, radix, 512, tenth);
  CHECK(limited.direct_limit == 40265318);
  CHECK(plan.correction - limited.correction ==
        384 * (plan.keys - limited.direct_limit));
  CHECK(limited.required() == plan.render);
  CHECK(limited.admit(limited.required()) == limited.required());
  CHECK(limited.admit(limited.required() + 1) == limited.required());
  CHECK_THROWS_WITH(
      limited.admit(limited.required() - 1),
      Catch::Matchers::ContainsSubstring("direct limit 40265318"));
  CHECK_THROWS_AS(
      plan_storage(4, 2, 1, 1, 0, regen, StorageModel::Streaming, 512, tenth),
      std::invalid_argument);
  const auto need = plan.required();
  CHECK_THROWS_WITH(plan.admit(need - 1), Catch::Matchers::ContainsSubstring(
                                              "aggregate correction requires " +
                                              std::to_string(need)));
  CHECK(plan.admit(need) == need);
  CHECK(plan.admit(need + 1) == need);
  const auto high = std::numeric_limits<size_t>::max();
  CHECK_THROWS_AS(plan_storage(high, 2, 32, 1, 0, regen, radix),
                  std::invalid_argument);
  CHECK_THROWS_AS(plan_storage(4, 2, 32, high, 0, regen, radix),
                  std::invalid_argument);
  CHECK_THROWS_AS(plan_storage(4, 2, 32, 1, 1, regen, radix),
                  std::invalid_argument);
  CHECK_THROWS_AS(plan_storage(4, 2, 129, 1, 0, regen, radix),
                  std::invalid_argument);
  CHECK_THROWS_AS(plan_storage(4, 2, 32, 1, 0, regen, radix, 0),
                  std::invalid_argument);
  Config c{256, 128, 128, 1, 1, 1, 113, 2, 512, 0, 2147483648, 5, 1, 0};
  CHECK(c.placement(70, {0, 1}) == Ids{2, 36});
  CHECK_THROWS_AS(c.placement(70, {70}), std::invalid_argument);
  CHECK_THROWS_AS(c.placement(70, {1, 1}), std::invalid_argument);
  CHECK(plan_storage(256, 128, 128, 70, 2, regen, radix).slots == 2);
}
}  // namespace
