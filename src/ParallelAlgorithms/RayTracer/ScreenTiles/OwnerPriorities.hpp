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

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityLane.hpp"

namespace screen_tiles::capture {
/// Exclusive synthetic owner arena. One serialized scheduler, no external
/// references into its slots. Freeze the selected owners until close().
/// Domain is the C8 address space including holes, not the eligible count.
/// The independent plan encodes tile + 1, or zero for an ineligible key.
// The explicit transport backs 4096 control bytes externally (including
// the owned message allocations). Both variants charge the full reservation.
template <size_t Domain, bool ExternalControl = false>
class alignas(64) OwnerPriorities {
  static_assert(Domain > 0 && Domain % 8 == 0);
  static constexpr size_t external = ExternalControl ? 4096 : 0;
  using Lane = PriorityLane;
  using Packet = Lane::Packet;
  struct alignas(64) PacketCell {
    Packet bytes{};
  };
  struct State {
    std::optional<Lane> lane;
    std::array<PacketCell, Lane::slots> packets{};
    alignas(64) std::array<PriorityRow, Lane::chunk> scratch{};
    uint64_t frame{}, binding{}, generation{}, attempt{};
    size_t owners{}, tile{}, key{}, cursor{};
    std::optional<Phase> phase{};
  };
  // Scratch, flight and descriptors from the two-credit layout. The
  // scheduler and packet snapshots share this region, never the writer.
  static constexpr size_t working = 384 + 2048 + 256;
  static_assert(sizeof(State) < working);
  static void require(bool ok) {
    if (!ok)
      throw std::invalid_argument("Invalid owner priority stage");
  }

 public:
  static constexpr size_t working_bytes() { return sizeof(State); }
  static size_t required(size_t domain) {
    return retention::add(Lane::required(domain, 2), aligned(domain));
  }
  static std::unique_ptr<OwnerPriorities> create(
      size_t capacity, uint64_t frame, uint64_t binding, size_t owners,
      std::span<const uint8_t> plan) {
    require(plan.size() == Domain && owners && owners <= 255 &&
            retention::add(sizeof(OwnerPriorities), external) ==
                required(Domain) &&
            capacity >= required(Domain) &&
            std::all_of(plan.begin(), plan.end(),
                        [owners](auto x) { return x <= owners; }));
    return std::unique_ptr<OwnerPriorities>(
        new OwnerPriorities(frame, binding, owners, plan));
  }
  OwnerPriorities(const OwnerPriorities&) = delete;
  OwnerPriorities& operator=(const OwnerPriorities&) = delete;
  ~OwnerPriorities() {
    // Destruction is never a substitute for missing release evidence.
    if (s_.lane && s_.lane->outstanding())
      std::terminate();
  }

  void begin(uint64_t generation, uint64_t attempt) {
    require(!s_.phase);
    if (s_.lane)
      s_.lane->begin(generation, attempt);
    else
      s_.lane.emplace(coverage_, Lane::required(Domain, 2), s_.frame,
                      s_.binding, generation, attempt, plan_);
    s_.generation = generation;
    s_.attempt = attempt;
    s_.tile = s_.key = s_.cursor = 0;
    s_.phase = Phase::Priorities;
  }

  // An alternate stage can lease only the scratch range, synchronously.
  // A callback must not retain its span. The old credit authority survives.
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

  // One finite pass per owner, including the trailing holes. Pressure
  // leaves both the plan index and the local score cursor unchanged.
  std::optional<Grant> produce(std::span<const TileState> tiles) {
    auto& lane = active();
    require(!lane.cancelled() && tiles.size() == s_.owners);
    if (lane.outstanding() == Lane::slots)
      return {};
    try {
      while (s_.tile < s_.owners) {
        std::array<size_t, Lane::chunk> keys{};
        size_t n = 0;
        auto end = s_.key;
        while (end < Domain && n < keys.size()) {
          if (plan_[end] == s_.tile + 1)
            keys[n++] = end;
          ++end;
        }
        auto read = [&] {
          return next_priority(tiles[s_.tile], s_.tile, s_.generation,
                               s_.attempt, s_.frame, s_.binding, s_.cursor);
        };
        if (!n) {
          require(!read());
          ++s_.tile;
          s_.cursor = s_.key = 0;
          continue;
        }
        const auto g = lane.reserve(s_.tile, n).value();
        for (size_t i = 0; i < n; ++i) {
          const auto row = read();
          require(row && row->address.key == keys[i]);
          s_.scratch[i] = *row;
        }
        lane.submit(g, std::span{s_.scratch}.first(n), body(g));
        s_.scratch = {};
        s_.key = end;
        return g;
      }
      return {};
    } catch (...) {
      lane.cancel();
      throw;
    }
  }

  // Only the owner accesses the lane. Copy the exact extent into an owned
  // transfer and validate the echo against the still-live submitted rows.
  void export_wire(const Grant& g, std::span<uint8_t> out)
    requires ExternalControl
  {
    require(active().submitted(g));
    const auto wire = body(g);
    require(out.size() == wire.size());
    std::copy(wire.begin(), wire.end(), out.begin());
  }
  void accept_echo(const Grant& g, std::span<const uint8_t> echo)
    requires ExternalControl
  {
    active().receive(g, echo);
  }
  unsigned pending(size_t slot)
    requires ExternalControl
  {
    return active().pending(slot);
  }

  // Local simulation only. A snapshot copy can be inspected by a test
  // oracle without lending a packet or decoded view across handback.
  struct Delivery {
    size_t extent;
    Packet bytes{};
  };
  Delivery deliver(const Grant& g) {
    const auto wire = body(g);
    active().receive(g, wire);
    Delivery result{wire.size()};
    std::copy(wire.begin(), wire.end(), result.bytes.begin());
    return result;
  }
  void confirm(const Grant& g, Lane::Return evidence) {
    active().confirm(g, evidence);
  }
  void cancel() { active().cancel(); }
  size_t live_bytes() const { return s_.lane ? s_.lane->live_bytes() : 0; }
  size_t covered() const { return s_.lane ? s_.lane->covered() : 0; }
  bool success() const {
    return s_.phase == Phase::Priorities && s_.tile == s_.owners &&
           s_.lane->success();
  }
  void close() {
    auto& lane = active();
    require(!lane.outstanding() && (lane.cancelled() || success()));
    s_.phase.reset();
  }

 private:
  OwnerPriorities(uint64_t frame, uint64_t binding, size_t owners,
                  std::span<const uint8_t> plan) {
    s_.frame = frame;
    s_.binding = binding;
    s_.owners = owners;
    std::copy(plan.begin(), plan.end(), plan_.begin());
  }
  Lane& active() {
    require(s_.phase == Phase::Priorities);
    return *s_.lane;
  }
  std::span<uint8_t> body(const Grant& g) {
    require(g.slot < Lane::slots && g.header.count &&
            g.header.count <= Lane::chunk);
    return std::span{s_.packets[g.slot].bytes}.first(
        Lane::header + Lane::stride * g.header.count);
  }
  State s_{};
  [[maybe_unused]] std::array<std::byte, working - sizeof(State)> spare_{};
  alignas(64) std::array<uint8_t, Domain> plan_{};
  alignas(64) std::array<uint8_t, Domain> coverage_{};
  [[maybe_unused]] alignas(64) std::array<std::byte, 4608> writer_{};
  [[maybe_unused]] std::array<std::byte, 4160 - external> control_{};
};
}  // namespace screen_tiles::capture
