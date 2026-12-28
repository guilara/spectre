// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"

#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace screen_tiles {
namespace {
static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53 &&
              sizeof(double) == sizeof(uint64_t));
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid ScreenTiles selection");
}
void add(uint64_t& value, uint64_t increment) {
  require(increment <= std::numeric_limits<uint64_t>::max() - value);
  value += increment;
}
uint64_t descending(double value) {
  return ~std::bit_cast<uint64_t>(value == 0. ? 0. : value);
}
void validate(const Score& s) {
  for (auto x :
       {s.influence, s.mixing, s.sigma.value_or(0.), s.severity.value_or(0.)})
    require(std::isfinite(x) && x >= 0.);
}

// Request only bytes through the first differing prefix digit.
uint8_t digit(const Score& s, uint64_t q, size_t index) {
  if (index == 0)
    return s.boundary ? 0 : s.sigma ? 1 : 2;
  const auto word =
      index <= 8    ? descending(s.boundary ? s.mixing : s.sigma.value_or(0.))
      : index <= 16 ? descending(s.influence)
                    : q;
  return static_cast<uint8_t>(word >> (56 - 8 * ((index - 1) % 8)));
}
}  // namespace

Priority priority(const Score& s, uint64_t q) {
  validate(s);
  Priority result{};
  for (size_t i = 0; i < result.size(); ++i)
    result[i] = digit(s, q, i);
  return result;
}

Histogram Combine::operator()(Histogram a, const Histogram& b) const {
  require(a.round == b.round);
  for (size_t i = 0; i < a.bins.size(); ++i)
    add(a.bins[i], b.bins[i]);
  add(a.contributors, b.contributors);
  add(a.examined, b.examined);
  add(a.selected, b.selected);
  add(a.missed_boundary, b.missed_boundary);
  a.fields ^= b.fields;
  a.decisions ^= b.decisions;
  return a;
}

Selection::Selection(uint64_t frame, uint64_t generation, uint64_t population,
                     uint64_t target,
                     std::optional<std::array<uint64_t, 2>> veto)
    : round{frame, generation, population, target, target, population},
      expected(veto) {
  require(target <= population);
  if (target == 0 || target == population)
    round.digit = round.prefix.size();
}

void Selection::accept(const Histogram& sum, size_t owners) {
  require(!complete && sum.round == round && sum.contributors == owners &&
          sum.examined == round.population);
  uint64_t total = 0;
  for (auto n : sum.bins)
    add(total, n);
  if (round.digit == round.prefix.size()) {
    const bool interior = round.target && round.target < round.population;
    require(sum.missed_boundary <= round.population - round.target &&
            total == round.population && sum.selected == round.target &&
            sum.bins[0] == round.target - interior &&
            sum.bins[1] == static_cast<uint64_t>(interior) &&
            sum.bins[2] == round.population - round.target &&
            (!expected || (sum.decisions == (*expected)[0] &&
                           sum.fields == (*expected)[1])));
    complete = true;
    return;
  }
  require(total == round.matches && round.residual && round.residual <= total);
  for (size_t i = 0; i < sum.bins.size(); ++i) {
    if (round.residual <= sum.bins[i]) {
      if (round.digit + 1 == round.prefix.size())
        require(sum.bins[i] == 1);
      round.prefix[round.digit++] = static_cast<uint8_t>(i);
      round.matches = sum.bins[i];
      return;
    }
    round.residual -= sum.bins[i];
  }
  require(false);
}

Histogram scan(const Round& r, const OwnerMask::Layout& layout, size_t tile,
               std::span<const Score> scores, std::optional<OwnerMask>& mask) {
  const auto n = OwnerMask::payload_size(layout, tile);
  const auto owned = layout.owned(tile);
  require(!mask && scores.size() == 8 * n &&
          (layout.plane() ? r.population <= 8 * layout.cells()
                          : r.population == 8 * layout.cells()) &&
          r.target <= r.population && r.digit <= r.prefix.size());
  Histogram h{r};
  h.contributors = 1;
  h.examined = 0;
  const bool final = r.digit == r.prefix.size();
  OwnerMask::Bytes bytes;
  if (final) {
    bytes.resize(n);
    h.fields = (14695981039346656037ULL ^ tile) * 1099511628211ULL;
  }
  for (size_t i = 0; i < scores.size(); ++i) {
    const size_t p = owned[i / 8];
    const auto& s = scores[i];
    if (layout.plane() && s.influence == 0.) {
      validate(s);
      require(s.mixing == 0.);
      continue;
    }
    ++h.examined;
    require(s.influence > 0.);
    const auto q = 8 * p + i % 8;
    if (!final) {
      validate(s);
      size_t j = 0;
      while (j < r.digit && digit(s, q, j) == r.prefix[j])
        ++j;
      if (j == r.digit)
        add(h.bins[digit(s, q, j)], 1);
      continue;
    }
    const auto key = priority(s, q);
    const size_t bucket = !r.target                                    ? 2
                          : r.target == r.population || key < r.prefix ? 0
                          : key == r.prefix                            ? 1
                                                                       : 2;
    add(h.bins[bucket], 1);
    if (bucket == 2 && s.boundary)
      ++h.missed_boundary;
    if (bucket < 2)
      bytes[i / 8] |= static_cast<uint8_t>(1U << (i % 8));
    for (auto x : {double(s.boundary), s.influence, s.mixing,
                   s.sigma.value_or(-1.), s.severity.value_or(-1.)})
      h.fields = (h.fields ^ std::bit_cast<uint64_t>(x)) * 1099511628211ULL;
  }
  if (final) {
    mask.emplace(layout, tile, std::move(bytes));
    h.selected = mask->count();
    h.decisions = mask->checksum(r.target, r.generation);
  }
  return h;
}
}  // namespace screen_tiles
