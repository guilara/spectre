// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityLane.hpp"

namespace screen_tiles::capture {
/// Private, serialized Synthetic stream. Geometry determines membership
/// independently of the score cursor. No references escape a pull.
template <size_t Domain, size_t Owners>
class alignas(64) PriorityDiscovery {
  static_assert(Domain > 0 && Domain % 8 == 0 && Owners > 0);
  using Lane = PriorityLane;
  struct alignas(64) PacketCell {
    Lane::Packet bytes{};
  };

 public:
  // Explicit value temporaries are outside the allocation. One serialized
  // builder or up to two mock deliveries plus tickets and pull temporaries.
  static constexpr size_t external = 2048;
  struct Owner {
    uint64_t expected{}, issued{}, last{};
    bool terminal{};
  };
  struct Visits {
    size_t candidates{}, positive{}, census{}, local{}, checked{}, audit{};
  };
  struct Delivery {
    size_t extent{};
    Lane::Packet bytes{};
  };
  static size_t required(size_t domain, size_t owners) {
    return retention::add(Lane::required(domain, Lane::slots),
                          aligned(retention::multiply(sizeof(Owner), owners)));
  }
  static size_t working_bytes() { return sizeof(State); }

  static std::unique_ptr<PriorityDiscovery> create(size_t capacity,
                                                   const Config& c) {
    const auto& s = c.snapshot;
    require(capacity >= required(Domain, Owners) &&
            retention::add(sizeof(PriorityDiscovery), external) ==
                required(Domain, Owners) &&
            s.operation == Operation::Synthetic && s.frame && s.image &&
            s.frame->margin && s.frame->horizontal != 0. &&
            s.frame->width == c.width && s.frame->height == c.height &&
            c.width && c.height && c.side && c.generation && s.attempt &&
            retention::multiply(retention::add(c.width, 4),
                                retention::add(c.height, 4)) == Domain / 8);
    c.check_binding();
    const auto layout = c.layout();
    require(layout.count() == Owners && layout.cells() == Domain / 8);
    const auto binding = RetentionPlan::bind(*s.image, s.operation, c.frame,
                                             retention::Refinement)
                             .binding();
    auto result = std::unique_ptr<PriorityDiscovery>(new PriorityDiscovery(
        layout, s.image->frame, binding, c.generation, s.attempt));
    result->discover();
    result->seal(c.keys());
    return result;
  }
  PriorityDiscovery(const PriorityDiscovery&) = delete;
  PriorityDiscovery& operator=(const PriorityDiscovery&) = delete;
  ~PriorityDiscovery() {
    if (s_.lane && s_.lane->outstanding())
      std::terminate();
  }

  void begin(uint64_t generation, uint64_t attempt) {
    require(!s_.phase && generation == s_.generation &&
            attempt >= s_.initial_attempt);
    if (s_.lane)
      s_.lane->begin(generation, attempt);
    else
      s_.lane.emplace(coverage_, Lane::required(Domain, 2), s_.frame,
                      s_.binding, generation, attempt,
                      std::span<const uint8_t>{}, s_.expected);
    for (auto& entry : owners_)
      entry = Owner{entry.expected};
    s_.attempt = attempt;
    s_.tile = s_.cursor = 0;
    s_.visits.local = s_.visits.checked = s_.visits.audit = 0;
    s_.phase = Phase::Priorities;
  }

  std::optional<Grant> produce(std::span<const TileState> tiles) {
    return pull([&](size_t tile, size_t& cursor) {
      require(tiles.size() == Owners && tiles[tile].live &&
              tiles[tile].live->plan.side == s_.layout.side());
      return next_priority(tiles[tile], tile, s_.generation, s_.attempt,
                           s_.frame, s_.binding, cursor);
    });
  }

  Delivery deliver(const Grant& g) {
    auto& lane = active();
    require(lane.submitted(g));
    const auto wire = body(g);
    Delivery echo{wire.size()};
    std::copy(wire.begin(), wire.end(), echo.bytes.begin());
    receive(g, std::span{echo.bytes}.first(echo.extent));
    return echo;
  }
  void receive(const Grant& g, std::span<const uint8_t> echo) {
    auto& lane = active();
    // Reject unrelated tickets without cancelling a newer attempt.
    require(lane.submitted(g));
    try {
      lane.receive(g, echo);
    } catch (...) {
      lane.cancel();
      throw;
    }
  }
  void confirm(const Grant& g, Lane::Return evidence) {
    active().confirm(g, evidence);
  }
  void cancel() { active().cancel(); }
  size_t covered() const { return s_.lane ? s_.lane->covered() : 0; }
  size_t live_bytes() const { return s_.lane ? s_.lane->live_bytes() : 0; }
  size_t cursor() const { return s_.cursor; }
  const Visits& visits() const { return s_.visits; }
  const Owner& owner(size_t id) const { return owners_.at(id); }
  bool eligible(size_t q) const {
    return (coverage_.at(q) & Lane::member) != 0;
  }
  // Provisional until close audits the sealed set.
  bool success() const {
    return s_.phase == Phase::Priorities && s_.lane && s_.tile == Owners &&
           s_.lane->success();
  }
  void close() {
    auto& lane = active();
    require(!lane.outstanding());
    if (!lane.cancelled()) {
      require(success());
      for (const auto& entry : owners_)
        require(entry.terminal && entry.expected == entry.issued);
      size_t count = 0;
      for (auto b : coverage_) {
        ++s_.visits.audit;
        require(b == 0 || b == (Lane::member | 2));
        count += b != 0;
      }
      require(count == s_.expected);
    }
    s_.phase.reset();
  }
  template <class F>
  void with_scratch(Phase phase, F&& use) {
    require(!s_.phase && (phase == Phase::Centers || phase == Phase::Direct));
    s_.phase = phase;
    try {
      use(std::as_writable_bytes(std::span{s_.scratch}));
    } catch (...) {
      s_.phase.reset();
      throw;
    }
    s_.phase.reset();
  }

 private:
  friend struct DiscoveryTest;
  static void require(bool ok) {
    if (!ok)
      throw std::invalid_argument("Invalid priority discovery");
  }
  struct State {
    OwnerMask::Layout layout;
    uint64_t frame, binding, generation, initial_attempt;
    uint64_t attempt{};
    size_t expected{}, tile{}, cursor{};
    std::optional<Phase> phase{};
    Visits visits{};
    std::optional<Lane> lane{};
    std::array<PacketCell, Lane::slots> packets{};
    alignas(64) std::array<PriorityRow, Lane::chunk> scratch{};
  };
  PriorityDiscovery(const OwnerMask::Layout& layout, uint64_t frame,
                    uint64_t binding, uint64_t generation, uint64_t attempt)
      : s_{layout, frame, binding, generation, attempt} {}

  // Stream the positive support of PerspectiveFilter::occurrences. The
  // angular factor is strictly positive for this validated Margin plane.
  void discover() {
    const auto& plane = s_.layout.plane().value();
    const auto width = static_cast<int64_t>(s_.layout.width());
    const auto height = static_cast<int64_t>(s_.layout.height());
    for (int64_t y = 0; y < height; ++y)
      for (int64_t x = 0; x < width; ++x)
        for (int64_t j = y - 2; j <= y + 2; ++j)
          for (int64_t i = x - 2; i <= x + 2; ++i) {
            const auto center = plane.cell(i, j);
            require(center < Domain / 8);
            for (size_t k = 0; k < 8; ++k) {
              const auto q = 8 * center + k;
              const auto p = plane.sample(q);
              ++s_.visits.candidates;
              if (ray_tracing::screen::gaussian_weight(
                      p[0] - static_cast<double>(x),
                      p[1] - static_cast<double>(y)) > 0.) {
                coverage_[q] = Lane::member;
                ++s_.visits.positive;
              }
            }
          }
  }
  void seal(size_t expected) {
    for (size_t q = 0; q < Domain; ++q) {
      ++s_.visits.census;
      if (eligible(q)) {
        ++owners_.at(s_.layout.sample_owner(q)).expected;
        ++s_.expected;
      }
    }
    require(s_.expected == expected);
  }
  void terminal(size_t id, uint64_t generation, uint64_t attempt) {
    require(id == s_.tile && id < Owners && generation == s_.generation &&
            attempt == s_.attempt);
    auto& entry = owners_[id];
    require(!entry.terminal && entry.issued == entry.expected);
    entry.terminal = true;
    ++s_.tile;
    s_.cursor = 0;
  }
  template <class Read>
  std::optional<Grant> pull(Read read) {
    auto& lane = active();
    require(!lane.cancelled());
    if (lane.outstanding() == Lane::slots)
      return {};
    try {
      while (s_.tile < Owners) {
        auto& entry = owners_[s_.tile];
        const auto next = [&] {
          const auto before = s_.cursor;
          auto row = read(s_.tile, s_.cursor);
          require(s_.cursor >= before &&
                  s_.cursor - before <= Domain - s_.visits.local);
          s_.visits.local += s_.cursor - before;
          return row;
        };
        if (entry.issued == entry.expected) {
          require(!next());
          terminal(s_.tile, s_.generation, s_.attempt);
          continue;
        }
        const auto n =
            std::min<size_t>(Lane::chunk, entry.expected - entry.issued);
        const auto g = lane.reserve(s_.tile, n).value();
        auto last = entry.last;
        for (size_t i = 0; i < n; ++i) {
          const auto row = next();
          require(row.has_value());
          const auto q = row->address.key;
          require(q < Domain && eligible(q) &&
                  s_.layout.sample_owner(q) == s_.tile &&
                  ((!i && !entry.issued) || last < q));
          ++s_.visits.checked;
          s_.scratch[i] = *row;
          last = q;
        }
        lane.submit(g, std::span{s_.scratch}.first(n), body(g));
        entry.issued += n;
        entry.last = last;
        return g;
      }
      require(s_.visits.local == Domain);
      return {};
    } catch (...) {
      lane.cancel();
      throw;
    }
  }
  Lane& active() {
    require(s_.phase == Phase::Priorities && s_.lane.has_value());
    return *s_.lane;
  }
  std::span<uint8_t> body(const Grant& g) {
    return std::span{s_.packets.at(g.slot).bytes}.first(
        Lane::header + Lane::stride * g.header.count);
  }
  // Same phase-exclusive capacity classes as the two-credit lane. Scalar
  // construction has no dynamic workspace. Retain room for writer and tails.
  static_assert(sizeof(State) < 2688);
  static_assert(2 * sizeof(Delivery) + 4 * sizeof(Grant) +
                    2 * sizeof(std::optional<PriorityRow>) +
                    sizeof(OwnerMask::Layout) <=
                external);
  static_assert(sizeof(Owner) == 32);
  State s_;
  [[maybe_unused]] std::array<std::byte, 2688 - sizeof(State)> spare_{};
  alignas(64) std::array<uint8_t, Domain> coverage_{};
  alignas(64) std::array<Owner, Owners> owners_{};
  [[maybe_unused]] alignas(
      64) std::array<std::byte, 4608 + 4160 - external> reserved_{};
};
}  // namespace screen_tiles::capture
