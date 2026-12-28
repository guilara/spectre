// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "Framework/TestHelpers.hpp"
#include "Parallel/Reduction.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"

namespace {
using namespace screen_tiles;
namespace d = ray_tracing::screen::diffuse;

void exhaust() {
  const OwnerMask::Layout l(4, 3, 2);
  std::vector<Score> scores;
  std::array<std::vector<Score>, 4> local{};
  for (size_t q = 0; q < 96; ++q) {
    Score s{q % 7 == 0, double(1 + q % 3), double(q % 5)};
    if (q % 4)
      s.sigma = double(q % 3);
    if (q % 2)
      s.severity = 700.;
    scores.push_back(s);
    local[l.sample_owner(q)].push_back(s);
  }
  const auto order = d::rank(scores, d::Policy::AmSigma);
  for (size_t k = 0; k <= scores.size(); ++k) {
    Selection controller(8, 9, scores.size(), k);
    std::array<std::optional<OwnerMask>, 4> masks{};
    size_t calls = 0;
    while (!controller.complete) {
      REQUIRE(++calls <= 26);
      const auto r = controller.round;
      Histogram sum{r};
      for (size_t i : {1UL, 3UL, 0UL, 2UL})
        sum = Combine{}(sum, scan(r, l, i, local[i], masks[i]));
      if (r.digit == 25)
        CHECK(sum.missed_boundary == (k < 14 ? 14 - k : 0));
      controller.accept(sum, 4);
      CHECK_THROWS_AS(controller.accept(sum, 4), std::invalid_argument);
    }
    CHECK(calls == (k && k < scores.size() ? 26 : 1));
    for (size_t i = 0; i < order.size(); ++i)
      CHECK(masks[l.sample_owner(order[i])]->selected(order[i]) == (i < k));
  }
}

void tied() {
  const Score tie{true, 1., -0.};
  Selection s(1, 2, 4, 2);
  const std::array<std::array<uint64_t, 2>, 2> ids{{{1, 4}, {2, 3}}};
  for (size_t digit = 0; digit < 25; ++digit) {
    Histogram sum{s.round};
    for (auto owner : ids) {
      Histogram h{s.round};
      h.contributors = 1;
      h.examined = 2;
      for (auto q : owner)
        ++h.bins[priority(tie, q)[digit]];
      sum = Combine{}(sum, h);
    }
    s.accept(sum, 2);
  }
  CHECK(s.round.prefix == priority(tie, 2));
  CHECK(priority(tie, 1) < s.round.prefix);
  CHECK(priority(tie, 3) > s.round.prefix);
  Histogram invalid{s.round};
  invalid.contributors = 2;
  invalid.examined = 4;
  invalid.selected = 2;
  invalid.bins[0] = 2;
  invalid.bins[2] = 2;
  CHECK_THROWS_AS(s.accept(invalid, 2), std::invalid_argument);
}

void failures() {
  Selection empty(1, 1, 0, 0);
  empty.accept(Histogram{empty.round}, 0);
  CHECK(empty.complete);
  CHECK_THROWS_AS(Selection(1, 1, 0, 1), std::invalid_argument);
  Selection s(1, 1, 8, 2);
  Histogram h{s.round};
  h.examined = 8;
  h.contributors = 1;
  CHECK_THROWS_AS(s.accept(h, 1), std::invalid_argument);
  auto other = h;
  ++other.round.digit;
  CHECK_THROWS_AS(Combine{}(h, other), std::invalid_argument);
  CHECK_THROWS_AS(s.accept(other, 1), std::invalid_argument);
  other = h;
  other.bins[8] = std::numeric_limits<uint64_t>::max();
  h.bins[8] = 1;
  CHECK_THROWS_AS(Combine{}(h, other), std::invalid_argument);
  other.bins[9] = 1;
  CHECK_THROWS_AS(s.accept(other, 1), std::invalid_argument);
  using Data =
      Parallel::ReductionData<Parallel::ReductionDatum<Histogram, Combine>>;
  Data a{h};
  a.combine(Data{h});
  CHECK(std::get<0>(a.data()).bins[8] == 2);
  CHECK(serialize_and_deserialize(h).round == s.round);
  CHECK(a.size() == (7 + 256 + 6) * sizeof(uint64_t) + 25);
  std::optional<OwnerMask> mask;
  const OwnerMask::Layout l(1, 1, 1);
  std::vector<Score> rows(8, Score{true, 1., 1.});
  CHECK_THROWS_AS(scan(s.round, l, 0, {}, mask), std::invalid_argument);
  auto bad = s.round;
  bad.digit = 26;
  CHECK_THROWS_AS(scan(bad, l, 0, rows, mask), std::invalid_argument);
  rows[0].influence = 0.;
  CHECK_THROWS_AS(scan(s.round, l, 0, rows, mask), std::invalid_argument);
  rows[0].influence = 1.;
  const OwnerMask swapped(l, 0, {12});
  s.expected = std::array<uint64_t, 2>{swapped.checksum(2, 1), 0};
  while (s.round.digit < 25)
    s.accept(scan(s.round, l, 0, rows, mask), 1);
  auto final = scan(s.round, l, 0, rows, mask);
  REQUIRE(mask);
  CHECK(swapped.count() == mask->count());
  (*s.expected)[1] = final.fields;
  CHECK_THROWS_AS(s.accept(final, 1), std::invalid_argument);
  CHECK_FALSE(s.complete);
  CHECK_THROWS_AS(scan(s.round, l, 0, rows, mask), std::invalid_argument);
}
}  // namespace

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Radix",
                  "[Unit][Parallel]") {
  const auto max = std::numeric_limits<double>::max();
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  const Score boundary{true, 1., 0.};
  CHECK(priority(boundary, 1) == priority({true, 1., -0., max, 2.}, 1));
  CHECK(priority(boundary, 1) < priority({false, max, 0., max}, 0));
  CHECK(priority({false, 1., max, 0.}, 1) < priority({false, max, max}, 0));
  CHECK(priority({false, 1., 0., std::nextafter(1., 2.)}, 1) <
        priority({false, 1., 0., 1.}, 0));
  CHECK(priority({false, max, 0.}, 1) < priority({false, 1., 0.}, 0));
  CHECK(priority({true, -0., 0.}, 0) == priority({true, 0., -0.}, 0));
  CHECK(priority(boundary, 255) < priority(boundary, 256));
  CHECK(priority(boundary, 1) < priority(boundary, 1ULL << 63));
  for (auto x : {nan, -1., std::numeric_limits<double>::infinity()}) {
    CHECK_THROWS_AS(priority({false, x, 0.}, 0), std::invalid_argument);
    CHECK_THROWS_AS(priority({false, 1., x}, 0), std::invalid_argument);
    CHECK_THROWS_AS(priority({true, 1., 0., x}, 0), std::invalid_argument);
    CHECK_THROWS_AS(priority({true, 1., 0., {}, x}, 0), std::invalid_argument);
  }
  Config c{256, 128, 32, 17, 1, 1, 113, 0, 512, 0, 2147483648, 5, 1, 0};
  const auto budget = c.validate(4, true);
  CHECK(budget < c.validate(4));
  c.capacity = budget;
  CHECK(c.placement(4, {}).size() == 32);
  c.capacity = budget - 1;
  CHECK_THROWS_AS(c.validate(4, true), std::invalid_argument);
  exhaust();
  tied();
  failures();
}
