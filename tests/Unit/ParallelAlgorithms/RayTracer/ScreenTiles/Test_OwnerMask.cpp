// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"

namespace {
using screen_tiles::OwnerMask;
using Layout = OwnerMask::Layout;

void reconstruct(size_t side, size_t pattern) {
  const Layout layout(10, 7, side);
  std::vector<size_t> global(9), restored(9);
  size_t expected = 0;
  for (size_t q = 0; q < 560; ++q) {
    if (pattern == 1 || (pattern == 2 && q % 2) ||
        (pattern == 3 && q >= 71 && q <= 89)) {
      global[q / 64] |= 1UL << (q % 64);
      ++expected;
    }
  }
  size_t bytes = 0, total = 0;
  for (size_t id = 0; id < layout.count(); ++id) {
    OwnerMask mask(layout, id, OwnerMask::extract(layout, id, global));
    const auto r = layout.rectangle(id);
    CHECK(mask.bytes().size() == r.width * r.height);
    CHECK(mask.bytes().capacity() == mask.bytes().size());
    bytes += mask.bytes().size();
    total += mask.count();
    for (size_t y = r.y; y < r.y + r.height; ++y)
      for (size_t x = r.x; x < r.x + r.width; ++x)
        for (size_t slot = 0; slot < 8; ++slot) {
          const size_t q = 8 * (10 * y + x) + slot;
          if (mask.selected(q))
            restored[q / 64] |= 1UL << (q % 64);
        }
    CHECK(mask.checksum(17, 1) != mask.checksum(17, 2));
    CHECK(std::move(mask).take().size() == r.width * r.height);
  }
  CHECK(restored == global);
  CHECK(total == expected);
  CHECK(bytes == 70);
}

// One terminal, many uses. On the smallest sphere a footprint may visit
// the same physical sample through more than one preimage.
void aliases() {
  namespace d = ray_tracing::screen::diffuse;
  const Layout l(4, 2, 1);
  // Physical cell 0 is consumed locally, across the north pole, across
  // the longitude seam and across a diagonal tile boundary.
  const std::array<size_t, 4> destinations{0, 2, 3, 7};
  const d::Stencil stencil(l, destinations);
  size_t q = 0;
  for (; q < 8; ++q) {
    size_t consumers = 0, uses = 0;
    for (size_t i = 0; i < destinations.size(); ++i) {
      const auto taps = stencil.taps(i);
      const auto count = std::count_if(taps.begin(), taps.end(), [&](auto tap) {
        return stencil.keys()[tap.key] == q;
      });
      consumers += count > 0;
      uses += static_cast<size_t>(count);
    }
    if (consumers == destinations.size() && uses > consumers)
      break;
  }
  REQUIRE(q < 8);
  const OwnerMask mask(l, q / 8, {static_cast<uint8_t>(1U << (q % 8))});
  REQUIRE(mask.selected(q));
  const auto hit = d::replacement({q,
                                   {},
                                   d::Status::Completed,
                                   {ray_tracing::SourceAssessment::Crossing,
                                    ray_tracing::PhotonStop::Source,
                                    {1., 0., 0.}}});
  const auto miss = d::replacement({q,
                                    {},
                                    d::Status::Completed,
                                    {ray_tracing::SourceAssessment::Incomplete,
                                     ray_tracing::PhotonStop::TimeLimit,
                                     {}}});
  std::vector<std::optional<ray_tracing::screen::Colors>> light(
      stencil.keys().size(), hit);
  for (size_t i = 0; i < destinations.size(); ++i) {
    const auto original = stencil.filter(i, light);
    CHECK(original.unknown == 0.);
    double sum = 0.;
    for (auto tap : stencil.taps(i))
      if (stencil.keys()[tap.key] == q) {
        light[tap.key] = miss;
        sum += tap.weight;
      }
    REQUIRE(sum > 0.);
    CHECK(stencil.filter(i, light).unknown ==
          approx(sum / original.denominator));
    for (auto tap : stencil.taps(i))
      if (stencil.keys()[tap.key] == q)
        light[tap.key] = hit;
    CHECK(stencil.filter(i, light).intensity == original.intensity);
  }
}
}  // namespace

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.OwnerMask",
                  "[Unit][Parallel]") {
  for (size_t i = 0; i < 4; ++i) {
    reconstruct(3, i);
    reconstruct(10, i);
  }
  const Layout l(10, 7, 3);
  const OwnerMask last(l, 11, {129});
  CHECK(last.selected(552));
  CHECK(last.selected(559));
  CHECK_FALSE(last.selected(553));
  CHECK_THROWS_AS(last.selected(551), std::invalid_argument);
  CHECK_THROWS_AS(last.selected(560), std::invalid_argument);
  CHECK_THROWS_AS(OwnerMask(l, 11, {}), std::invalid_argument);
  CHECK_THROWS_AS(OwnerMask(l, 11, {1, 2}), std::invalid_argument);
  CHECK_THROWS_AS(OwnerMask::extract(l, 11, {}), std::invalid_argument);
  CHECK_THROWS_AS(OwnerMask::payload_size(l, 12), std::invalid_argument);
  CHECK_THROWS_AS(Layout(1, 0, 1), std::invalid_argument);
  const auto big = std::numeric_limits<size_t>::max();
  CHECK_THROWS_AS(Layout(big, 2, 1), std::invalid_argument);
  CHECK_THROWS_AS(OwnerMask::payload_size(Layout(big, 1, 1), 0),
                  std::invalid_argument);
  const Layout large(4096, 3072, 32);
  CHECK(OwnerMask::payload_size(large, 0) == 1024);
  CHECK(large.count() * OwnerMask::payload_size(large, 0) == 12582912);
  aliases();
}
