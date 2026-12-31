// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "TestTrace.hpp"

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "InjectedOwners.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerPriorities.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityDiscovery.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityLane.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace {
bool trace_summary() {
  return screen_tiles::test_trace() ||
         std::getenv("SPECTRE_TEST_PRIORITY_TRACE") != nullptr;
}
}  // namespace

namespace screen_tiles::capture {
// Test-only fault injection. No alternate production source of membership.
struct DiscoveryTest {
  using Arena = PriorityDiscovery<2640, 6>;
  static void malformed(const Config& c, std::span<const TileState> tiles) {
    for (size_t fault = 0; fault < 10; ++fault) {
      auto arena = Arena::create(Arena::required(2640, 6), c);
      arena->begin(1, 1);
      const auto a = arena->produce(tiles).value();
      const auto b = arena->produce(tiles).value();
      const auto prior = arena->deliver(a);
      using R = PriorityLane::Return;
      for (auto r : {R::Done, R::Ack, R::Producer, R::Service, R::Data})
        arena->confirm(a, r);
      auto& lane = arena->active();
      PriorityLane::Packet packet{};
      auto wire = arena->body(b);
      std::copy(wire.begin(), wire.end(), packet.begin());
      auto* last = packet.data() + 160;
      auto put = [](uint8_t* out, uint64_t value) {
        for (size_t j = 0; j < 8; ++j)
          out[j] = static_cast<uint8_t>(value >> (8 * j));
      };
      size_t extent = packet.size();
      switch (fault) {
        case 0:
          std::copy_n(packet.data() + 64, 48, last);
          break;
        case 1:
          std::copy_n(prior.bytes.data() + 64, 48, last);
          break;
        case 2:
        case 3: {
          size_t q = 0;
          while (q < 2640 &&
                 (fault == 2 ? !arena->eligible(q) ||
                                   arena->s_.layout.sample_owner(q) == 0
                             : arena->eligible(q) ||
                                   arena->s_.layout.sample_owner(q) != 0))
            ++q;
          REQUIRE(q < 2640);
          put(last + 8, q);
          for (size_t j = 0; j < 8; ++j)
            last[40 - j] = static_cast<uint8_t>(q >> (8 * j));
          break;
        }
        case 4:
          extent -= 48;
          put(packet.data() + 48, 2);
          break;
        case 5:
          REQUIRE_FALSE(tiles[0].live->selected(5));
          last[24] ^= 1;
          break;
        case 6:
          last[47] = 1;
          break;
        case 7:
          packet[16] ^= 1;
          break;
        case 8:
          packet[8] ^= 1;
          break;
        case 9:
          break;
        default:
          throw std::logic_error("Unknown discovery fault");
      }
      auto echo = std::span{packet}.first(extent);
      put(packet.data() + 56, PriorityLane::digest(echo.subspan(64)));
      if (fault == 9)
        packet[56] ^= 1;
      // Observe rejection before the scheduler intentionally revokes coverage.
      const auto before = arena->coverage_;
      CHECK_THROWS_AS(lane.receive(b, echo), std::invalid_argument);
      CHECK(before == arena->coverage_);
      CHECK(lane.pending(b.slot) == 63);
      CHECK(lane.covered() == 3);
      CHECK_THROWS_AS(lane.confirm(b, R::Ack), std::invalid_argument);
      CHECK_THROWS_AS(arena->receive(b, echo), std::invalid_argument);
      CHECK(lane.cancelled());
      CHECK_FALSE(arena->success());
      CHECK(lane.covered() == 0);
      for (size_t q = 0; q < before.size(); ++q)
        Arena::require(arena->coverage_[q] ==
                       (before[q] & PriorityLane::member));
      CHECK_THROWS_AS(arena->close(), std::invalid_argument);
      for (auto r : {R::Done, R::Producer, R::Data, R::Ack, R::Control})
        arena->confirm(b, r);
      arena->confirm(a, R::Control);
      CHECK_THROWS_AS(arena->close(), std::invalid_argument);
      arena->confirm(b, R::Service);
      arena->close();
      arena->begin(1, 2);
      for (size_t q = 0; q < before.size(); ++q)
        Arena::require(arena->coverage_[q] ==
                       (before[q] & PriorityLane::member));
      arena->cancel();
      arena->close();
    }
  }

  static void producer_faults() {
    using A = PriorityDiscovery<8, 1>;
    for (size_t fault = 0; fault < 4; ++fault) {
      A arena(OwnerMask::Layout(1, 1, 1), 1, 2, 1, 1);
      for (size_t i = 0; i < 6; ++i)
        arena.coverage_[i] = PriorityLane::member;
      arena.seal(6);
      arena.begin(1, 1);
      const auto read = [fault](size_t,
                                size_t& pos) -> std::optional<PriorityRow> {
        auto q = pos++;
        if (q == 5) {
          if (fault == 0)
            return {};
          // Duplicate in packet, duplicate of earlier packet, hole.
          q = fault == 1 ? 4 : fault == 2 ? 2 : 6;
        }
        return PriorityRow{{1, q}, priority(Score{true, 1., 1.}, q)};
      };
      const auto g = arena.pull(read).value();
      arena.deliver(g);
      CHECK_THROWS_AS(arena.pull(read), std::invalid_argument);
      CHECK(arena.owner(0).issued == 3);
      CHECK(arena.active().cancelled());
      CHECK_FALSE(arena.success());
      CHECK_THROWS_AS(arena.close(), std::invalid_argument);
      using R = PriorityLane::Return;
      for (auto r :
           {R::Done, R::Ack, R::Producer, R::Service, R::Data, R::Control})
        arena.confirm(g, r);
      arena.close();
    }
  }

  template <size_t N>
  static void wide() {
    using A = PriorityDiscovery<8 * N, N>;
    using R = PriorityLane::Return;
    static_assert(sizeof(typename A::Owner) == 32);
    REQUIRE(A::required(8 * N, N) == sizeof(A) + A::external);
    for (bool holes : {true, false}) {
      A arena(OwnerMask::Layout(N, 1, 1), 1, 2, 1, 1);
      const size_t first = 8 * (N - 1);
      if (!holes)
        for (size_t q = first; q < 8 * N; ++q)
          arena.coverage_[q] = PriorityLane::member;
      arena.seal(holes ? 0 : 8);
      arena.begin(1, 1);
      const auto read = [&](size_t owner,
                            size_t& pos) -> std::optional<PriorityRow> {
        if (pos == 8 || holes || owner != N - 1) {
          pos = 8;
          return {};
        }
        auto q = first + pos++;
        return PriorityRow{{1, q}, priority(Score{true, 1., 1.}, q)};
      };
      CHECK_THROWS_AS(arena.terminal(1, 1, 1), std::invalid_argument);
      CHECK_THROWS_AS(arena.terminal(0, 1, 2), std::invalid_argument);
      for (size_t i = 0; !holes && i < 3; ++i) {
        auto g = arena.pull(read).value();
        A::require(g.header.owner == N - 1 && g.header.serial == i + 1);
        arena.deliver(g);
        for (auto r :
             {R::Ack, R::Service, R::Done, R::Producer, R::Data, R::Control})
          arena.confirm(g, r);
      }
      // Even full coverage lacks the final exhaustion terminal.
      CHECK_FALSE(arena.success());
      CHECK_THROWS_AS(arena.close(), std::invalid_argument);
      CHECK_FALSE(arena.pull(read));
      CHECK_THROWS_AS(arena.terminal(N - 1, 1, 1), std::invalid_argument);
      CHECK(arena.success());
      arena.close();
      for (size_t i = 0; i < N; ++i)
        A::require(arena.owner(i).terminal);
      CHECK(arena.visits().local == 8 * N);
      CHECK(arena.visits().audit == 8 * N);
    }
    std::array<uint8_t, 8> plan{};
    using Old = OwnerPriorities<8>;
    if constexpr (N > 255) {
      CHECK_THROWS_AS(Old::create(sizeof(Old), 1, 2, N, plan),
                      std::invalid_argument);
    } else {
      plan[0] = 255;
      CHECK(Old::create(sizeof(Old), 1, 2, N, plan) != nullptr);
    }
    if (trace_summary())
      std::printf("WIDE owner=%zu count=%zu roster=%zu arena=%zu\n", N - 1, N,
                  sizeof(typename A::Owner), sizeof(A));
  }
};
}  // namespace screen_tiles::capture

namespace {
using namespace screen_tiles;
namespace cap = screen_tiles::capture;
using cap::Credits;
using cap::Grant;
using cap::Phase;
constexpr uint64_t frame_id = 9007199254741009UL;
const Score tie{true, 1., 1.};

void require_valid(bool valid) {
  if (!valid)
    throw std::logic_error("Invalid mock capture");
}
void put(uint8_t* p, uint64_t word) {
  for (size_t i = 0; i < 8; ++i)
    p[i] = static_cast<uint8_t>(word >> (8 * i));
}
uint64_t get(const uint8_t* p) {
  uint64_t word = 0;
  for (size_t i = 0; i < 8; ++i)
    word |= uint64_t{p[i]} << (8 * i);
  return word;
}
uint64_t digest(const uint8_t* p, size_t n) {
  uint64_t h = 14695981039346656037ULL;
  for (size_t i = 0; i < n; ++i)
    h = (h ^ p[i]) * 1099511628211ULL;
  return h;
}

// Two producers, two credits, three rows per batch and packet. The fixture
// carves its own slices from one allocation without consulting layout offsets.
struct Sink {
  Phase phase;
  const OwnerMask::Layout& owners;
  static constexpr size_t control = 4096;
  size_t stride, domain, capacity, used = 64 + control, live = 0, high = 0,
                                   rows = 0;
  std::unique_ptr<uint8_t[]> slab;
  uint8_t *base, *coverage, *writer, *readback, *index;
  std::array<uint8_t*, 2> scratch{};
  std::array<std::array<uint8_t*, 4>, 2> copies{};
  std::span<Credits::Slot> slots;
  std::optional<Credits> credits;

  uint8_t* take(size_t n) {
    auto* p = base + (used - 64 - control);
    used += ((n + 63) / 64) * 64;
    require_valid(used <= capacity);
    return p;
  }
  Sink(Phase stage, const OwnerMask::Layout& partition,
       const cap::Layout& model)
      : phase(stage),
        owners(partition),
        stride(stage == Phase::Centers  ? 272
               : stage == Phase::Direct ? 152
                                        : 48),
        domain(partition.cells() * (stage == Phase::Centers ? 1 : 8)),
        capacity(model.bytes()),
        slab(std::make_unique<uint8_t[]>(capacity - control)) {
    void* start = slab.get();
    size_t space = capacity - control;
    base = static_cast<uint8_t*>(
        std::align(64, capacity - control - 64, start, space));
    require_valid(base != nullptr);

    index = take(4096);
    coverage = take(domain);
    for (auto& p : scratch)
      p = take(3 * stride);
    for (auto& group : copies)
      for (auto& p : group)
        p = take(64 + 3 * stride);
    writer = take(64 + 3 * stride);
    readback = take(64 + 3 * stride);
    auto* table =
        reinterpret_cast<Credits::Slot*>(take(2 * sizeof(Credits::Slot)));
    std::uninitialized_value_construct_n(table, 2);
    slots = {table, 2};
    require_valid(used == capacity && stride == model.stride);
    credits.emplace(slots, model, capacity, phase, 123, 1, 1, 3);
  }
  size_t owner(size_t key) const {
    return phase == Phase::Centers ? owners.owner(key)
                                   : owners.sample_owner(key);
  }
  std::optional<Grant> request(size_t tile, size_t count) {
    auto g = credits->acquire(tile, count);
    if (g)
      high = std::max(high, ++live);
    require_valid(live == credits->outstanding());
    return g;
  }
  // No row is touched until the grant is verified. Synthetic values only.
  void send(const Grant& grant, std::span<const size_t> keys) {
    const auto& h = grant.header;
    require_valid(credits->producing(grant) && keys.size() == h.count);
    auto* batch = scratch.at(grant.slot);
    for (size_t i = 0; i < keys.size(); ++i) {
      const auto key = keys[i];
      require_valid(key < domain && owner(key) == h.owner &&
                    coverage[key] == 1);
      coverage[key] = 2;
      auto* row = batch + i * stride;
      put(row, frame_id);
      put(row + 8, key);
      if (phase == Phase::Priorities) {
        const auto bytes = priority(tie, key);
        std::copy(bytes.begin(), bytes.end(), row + 16);
      } else {
        for (size_t j = 16; j < stride; j += 8)
          put(row + j,
              (j == stride - 8 || (phase == Phase::Centers && j == 128))
                  ? 1
                  : std::bit_cast<uint64_t>(double(key + j)));
      }
    }
    auto& group = copies[grant.slot];
    auto* p = group[0];
    size_t offset = 0;
    for (auto value : {h.version_phase, h.binding, h.generation, h.attempt,
                       h.owner, h.serial, h.count}) {
      put(p + offset, value);
      offset += 8;
    }
    const size_t n = keys.size() * stride;
    put(p + 56, digest(batch, n));
    std::copy_n(batch, n, p + 64);
    for (size_t i = 1; i < 4; ++i)
      std::copy_n(group[i - 1], 64 + n, group[i]);
    credits->submit(grant);
  }
  void consume(const Grant& g) {
    require_valid(credits->submitted(g));
    const auto& h = g.header;
    const size_t n = h.count * stride;
    const auto& group = copies[g.slot];
    std::copy_n(group[3], 64 + n, writer);
    std::copy_n(writer, 64 + n, readback);
    require_valid(std::equal(readback, readback + 64 + n, group[0]));
    put(index, digest(readback + 64, n));
    require_valid(get(index) == get(readback + 56));
    for (size_t i = 0; i < h.count; ++i) {
      const auto* row = readback + 64 + i * stride;
      const auto key = get(row + 8);
      require_valid(get(row) == frame_id && key < domain &&
                    coverage[key] == 2 && owner(key) == h.owner);
      if (phase == Phase::Priorities) {
        const auto bytes = priority(tie, key);
        require_valid(std::equal(bytes.begin(), bytes.end(), row + 16));
      } else {
        require_valid(get(row + 16) ==
                          std::bit_cast<uint64_t>(double(key + 16)) &&
                      get(row + stride - 8) == 1);
      }
      coverage[key] = 3;
      ++rows;
    }
    credits->release(g);
    require_valid(--live == credits->outstanding());
  }
  bool complete() const {
    return !credits->cancelled() && !live && !credits->outstanding() &&
           std::all_of(coverage, coverage + domain,
                       [](auto x) { return x == 0 || x == 3; });
  }
};
static_assert(sizeof(Sink) < 4096);
using Lane = cap::PriorityLane;
using Evidence = Lane::Return;
constexpr std::array returns{Evidence::Done,     Evidence::Ack,
                             Evidence::Producer, Evidence::Service,
                             Evidence::Data,     Evidence::Control};

void sparse_keys() {
  std::array<uint8_t, 16> plan{}, coverage{};
  plan[1] = plan[13] = 1;
  plan[7] = 2;
  const auto bytes = Lane::required(plan.size(), 2);
  Lane lane(coverage, bytes, frame_id, 42, 1, 1, plan);
  auto a = lane.reserve(0, 2).value();
  auto b = lane.reserve(1, 1).value();
  auto row = [](size_t key) {
    return cap::PriorityRow{{frame_id, key}, priority(tie, key)};
  };
  Lane::Packet packet{};
  auto body = std::span{packet}.first(160);
  for (size_t wrong : {1u, 2u, 7u, 16u}) {
    const std::array bad{row(1), row(wrong)};
    CHECK_THROWS_AS(lane.submit(a, bad, body), std::invalid_argument);
    CHECK(lane.covered() == 0);
  }
  const std::array good{row(13), row(1)};
  lane.submit(a, good, body);
  lane.receive(a, body);
  for (auto r : returns)
    lane.confirm(a, r);
  CHECK_FALSE(lane.success());
  const std::array other{row(7)};
  auto tail = std::span{packet}.first(112);
  lane.submit(b, other, tail);
  lane.receive(b, tail);
  for (auto r : returns)
    lane.confirm(b, r);
  CHECK(lane.success());
  std::array<uint8_t, 16> empty_coverage{};
  const std::array<uint8_t, 16> holes{};
  Lane empty(empty_coverage, bytes, frame_id, 43, 1, 1, holes);
  CHECK(empty.success());
  CHECK(empty.covered() == 0);
}

template <bool Discover = false>
void owner_stream() {
  std::array<TileState, 6> tiles{};
  const auto c = screen_tiles::test::inject_margin(tiles);
  const auto layout = c.layout();
  REQUIRE(layout.cells() == 330);
  REQUIRE(c.keys() == 2312);
  REQUIRE(c.frame == 4398052664007164070ULL);
  const auto binding =
      RetentionPlan::bind(*c.snapshot.image, c.snapshot.operation, c.frame,
                          retention::Refinement)
          .binding();
  using Legacy = cap::OwnerPriorities<2640>;
  using Arena = std::conditional_t<Discover, cap::DiscoveryTest::Arena, Legacy>;
  std::array<uint8_t, 2640> plan{};
  std::array<size_t, 6> counts{};
  for (size_t pixel = 0; pixel < 198; ++pixel)
    for (auto tap : layout.plane()->occurrences(pixel))
      if (tap.weight > 0.)
        plan.at(tap.key) =
            static_cast<uint8_t>(1 + layout.sample_owner(tap.key));
  for (auto owner : plan)
    if (owner)
      ++counts.at(owner - 1);
  constexpr std::array<size_t, 6> expected{568, 475, 363, 367, 307, 232};
  REQUIRE(counts == expected);
  std::unique_ptr<Arena> arena;
  if constexpr (Discover) {
    const auto bytes = Arena::required(2640, 6);
    REQUIRE(bytes == sizeof(Arena) + Arena::external);
    CHECK(bytes == 14336);
    if (trace_summary())
      std::printf(
          "BUDGET charged=%zu external=%zu layout=%zu optionalRow=%zu\n", bytes,
          Arena::external, sizeof(OwnerMask::Layout),
          sizeof(std::optional<cap::PriorityRow>));
    CHECK_THROWS_AS(Arena::create(bytes - 1, c), std::invalid_argument);
    CHECK_THROWS_AS(Arena::required(2640, std::numeric_limits<size_t>::max()),
                    std::overflow_error);
    CHECK_THROWS_AS(Arena::required(std::numeric_limits<size_t>::max(), 6),
                    std::overflow_error);
    arena = Arena::create(bytes, c);
    for (size_t q = 0; q < plan.size(); ++q) {
      require_valid(arena->eligible(q) == bool(plan[q]));
      if (std::getenv("SPECTRE_TEST_PRIORITY_TRACE") != nullptr)
        std::printf("MEMBER %zu %zu %d\n", q, layout.sample_owner(q),
                    int(arena->eligible(q)));
    }
    for (size_t i = 0; i < counts.size(); ++i)
      CHECK(arena->owner(i).expected == expected[i]);
    CHECK_THROWS_AS(arena->begin(2, 1), std::invalid_argument);
  } else {
    const auto bytes = Arena::required(plan.size());
    REQUIRE(bytes == 16832);
    CHECK_THROWS_AS(Arena::required(std::numeric_limits<size_t>::max()),
                    std::overflow_error);
    CHECK_THROWS_AS(Arena::create(bytes - 1, frame_id, binding, 6, plan),
                    std::invalid_argument);
    CHECK_THROWS_AS(Arena::create(11520, frame_id, binding, 6, plan),
                    std::invalid_argument);
    // Same cardinality, different partition. No row may escape on mismatch.
    auto wrong = plan;
    std::swap(wrong[0], wrong[56]);
    REQUIRE(wrong[0] != plan[0]);
    auto bad = Arena::create(bytes, frame_id, binding, 6, wrong);
    bad->begin(1, 1);
    CHECK_THROWS_AS(bad->produce(tiles), std::invalid_argument);
    CHECK_FALSE(bad->success());
    bad->close();
    bad.reset();
    // A missing owner must be checked even when it requests no packets.
    wrong.fill(0);
    bad = Arena::create(bytes, frame_id, binding, 6, wrong);
    bad->begin(1, 1);
    CHECK_FALSE(bad->success());
    CHECK_THROWS_AS(bad->produce(tiles), std::invalid_argument);
    bad->close();
    bad.reset();
    arena = Arena::create(bytes, frame_id, binding, 6, plan);
  }
  size_t cursor = 0;
  CHECK_THROWS_AS(
      cap::next_priority(tiles[0], 0, 1, 1, frame_id, binding + 1, cursor),
      std::invalid_argument);
  CHECK_THROWS_AS(
      cap::next_priority(tiles[0], 0, 1, 1, frame_id + 1, binding, cursor),
      std::invalid_argument);
  CHECK_THROWS_AS(
      cap::next_priority(tiles[1], 0, 1, 1, frame_id, binding, cursor),
      std::invalid_argument);
  CHECK_THROWS_AS(
      cap::next_priority(tiles[0], 0, 2, 1, frame_id, binding, cursor),
      std::invalid_argument);

  const auto compete = [&] { arena->with_scratch(Phase::Direct, [](auto) {}); };
  arena->begin(1, 1);
  CHECK_THROWS_AS(compete(), std::invalid_argument);
  CHECK_THROWS_AS(arena->close(), std::invalid_argument);

  // Test-only oracle. Encode score fields independently of priority().
  std::array<Priority, 2640> oracle{}, received{};
  std::array<bool, 2640> seen{};
  for (size_t t = 0; t < tiles.size(); ++t) {
    cap::final_scores(tiles[t], t, 1, [&](size_t q, const Score& score) {
      auto& p = oracle.at(q);
      require_valid(plan.at(q) == t + 1 && p == Priority{});
      p[0] = score.boundary ? 0 : score.sigma ? 1 : 2;
      const auto number = [](double x) {
        return ~std::bit_cast<uint64_t>(x == 0. ? 0. : x);
      };
      const auto first =
          number(score.boundary ? score.mixing : score.sigma.value_or(0.));
      for (size_t j = 0; j < 8; ++j) {
        p[8 - j] = static_cast<uint8_t>(first >> (8 * j));
        p[16 - j] = static_cast<uint8_t>(number(score.influence) >> (8 * j));
        p[24 - j] = static_cast<uint8_t>(q >> (8 * j));
      }
    });
  }
  const bool trace = std::getenv("SPECTRE_TEST_PRIORITY_TRACE") != nullptr;
  size_t batches = 0, tails = 0;
  auto consume = [&](const Grant& g, Evidence hold) {
    const auto delivery = arena->deliver(g);
    const auto& packet = delivery.bytes;
    const auto n = g.header.count;
    const auto owner = g.header.owner;
    require_valid(
        delivery.extent == 64 + 48 * n &&
        std::all_of(packet.data() + delivery.extent,
                    packet.data() + packet.size(),
                    [](uint8_t byte) { return byte == 0; }) &&
        n == std::min(counts.at(owner), size_t{3}) && n > 0 &&
        get(packet.data()) == 258 && get(packet.data() + 8) == binding &&
        get(packet.data() + 16) == 1 && get(packet.data() + 24) == 1 &&
        get(packet.data() + 32) == owner &&
        get(packet.data() + 40) == g.header.serial &&
        get(packet.data() + 48) == n &&
        get(packet.data() + 56) == digest(packet.data() + 64, 48 * n));
    counts[owner] -= n;
    ++batches;
    tails += n < 3;
    for (size_t i = 0; i < n; ++i) {
      const auto* row = packet.data() + 64 + i * 48;
      const auto q = get(row + 8);
      require_valid(
          get(row) == frame_id && plan.at(q) == owner + 1 && !seen.at(q) &&
          std::equal(row + 16, row + 41, oracle[q].begin()) &&
          std::all_of(row + 41, row + 48, [](uint8_t b) { return b == 0; }));
      seen[q] = true;
      std::copy_n(row + 16, 25, received[q].begin());
      if (trace) {
        std::printf("ROW %zu %zu ", owner, q);
        for (size_t j = 0; j < 48; ++j)
          std::printf("%02x", unsigned(row[j]));
        std::printf("\n");
      }
    }
    for (auto r : returns)
      if (r != hold)
        arena->confirm(g, r);
  };
  const auto a = arena->produce(tiles).value();
  const auto b = arena->produce(tiles).value();
  consume(b, Evidence::Producer);
  consume(a, Evidence::Data);
  CHECK(arena->live_bytes() == 416);
  CHECK_FALSE(arena->produce(tiles));
  CHECK_THROWS_AS(arena->begin(1, 2), std::invalid_argument);
  arena->confirm(b, Evidence::Producer);
  size_t serial = 2, denied = 0;
  while (auto g = arena->produce(tiles)) {
    require_valid(g->header.serial == ++serial);
    require_valid(g->slot == b.slot && arena->live_bytes() <= 416);
    if (g->header.count == 1)
      require_valid(arena->live_bytes() == 320);
    consume(*g, Evidence::Control);
    if (counts[g->header.owner] == 1 && g->header.count == 3) {
      // A still owns its data. This packet has Ack and Done but retains
      // control. Admitting the next one-row tail would account for 528 B.
      CHECK(arena->live_bytes() + 112 == 528);
      if constexpr (Discover) {
        const auto saved = arena->cursor();
        CHECK_FALSE(arena->produce(tiles));
        CHECK(arena->cursor() == saved);
        ++denied;
      } else {
        CHECK_FALSE(arena->produce(tiles));
      }
    }
    arena->confirm(*g, Evidence::Control);
  }
  CHECK(arena->covered() == 2312);
  CHECK_FALSE(arena->success());
  CHECK_THROWS_AS(arena->close(), std::invalid_argument);
  CHECK_THROWS_AS(compete(), std::invalid_argument);
  arena->confirm(a, Evidence::Data);
  REQUIRE(arena->success());
  CHECK(batches == 774);
  CHECK(std::all_of(counts.begin(), counts.end(),
                    [](size_t n) { return n == 0; }));
  CHECK(tails == 5);
  std::vector<size_t> ranked;
  for (size_t q = 0; q < plan.size(); ++q) {
    require_valid(seen[q] == bool(plan[q]));
    if (seen[q])
      ranked.push_back(q);
  }
  std::sort(ranked.begin(), ranked.end(),
            [&](auto x, auto y) { return received[x] < received[y]; });
  std::array<bool, 2640> selected{};
  for (size_t i = 0; i < 231; ++i) {
    selected[ranked.at(i)] = true;
    if (trace)
      std::printf("RANK %zu\n", ranked[i]);
  }
  for (size_t q = 0; q < plan.size(); ++q) {
    require_valid(tiles[layout.sample_owner(q)].live->selected(q) ==
                  selected[q]);
    if (trace && selected[q])
      std::printf("DIRECT %zu\n", q);
  }
  if (trace_summary())
    std::printf(
        "OWNER bytes=%zu lane=%zu working=%zu batches=%zu tails=%zu keys=%zu "
        "selected=231\n",
        sizeof(Arena), sizeof(Lane), Arena::working_bytes(), batches, tails,
        ranked.size());
  arena->close();
  if constexpr (Discover) {
    const auto& v = arena->visits();
    CHECK(denied == 5);
    CHECK(v.candidates == 39600);
    CHECK(v.positive == 19930);
    CHECK(v.census == 2640);
    CHECK(v.local == 2640);
    CHECK(v.checked == 2312);
    CHECK(v.audit == 2640);
    for (size_t i = 0; i < counts.size(); ++i) {
      CHECK(arena->owner(i).terminal);
      CHECK(arena->owner(i).issued == expected[i]);
    }
    if (trace_summary())
      std::printf(
          "DISCOVERY candidates=%zu positive=%zu census=%zu local=%zu "
          "checked=%zu audit=%zu denied=%zu roster=%zu delivery=%zu "
          "packet=%zu grant=%zu align=%zu\n",
          v.candidates, v.positive, v.census, v.local, v.checked, v.audit,
          denied, sizeof(typename Arena::Owner),
          sizeof(typename Arena::Delivery), sizeof(Lane::Packet), sizeof(Grant),
          alignof(Arena));
  }
  arena->with_scratch(Phase::Centers, [&](auto scratch) {
    CHECK(scratch.size() == 144);
    CHECK_THROWS_AS(arena->begin(1, 2), std::invalid_argument);
  });
  CHECK_THROWS_AS(arena->begin(1, 1), std::logic_error);
  arena->begin(1, 2);
  CHECK_THROWS_AS(arena->produce(tiles), std::invalid_argument);
  arena->close();
  // Simulate a new owner attempt over the same frozen scores.
  for (auto& tile : tiles)
    tile.live->plan.snapshot.attempt = 3;
  arena->begin(1, 3);
  const auto retry = arena->produce(tiles).value();
  CHECK_THROWS_AS(arena->deliver(a), std::invalid_argument);
  CHECK_THROWS_AS(arena->confirm(a, Evidence::Done), std::invalid_argument);
  arena->deliver(retry);
  arena->cancel();
  for (auto r : returns)
    if (r != Evidence::Service)
      arena->confirm(retry, r);
  CHECK(arena->covered() == 0);
  CHECK_THROWS_AS(arena->begin(2, 1), std::invalid_argument);
  CHECK_THROWS_AS(arena->close(), std::invalid_argument);
  CHECK_THROWS_AS(compete(), std::invalid_argument);
  arena->confirm(retry, Evidence::Service);
  arena->close();
  compete();
}

void margin(size_t k) {
  const OwnerMask::Layout owners(18, 11, 7, 90., true);
  REQUIRE(owners.cells() == 330);
  REQUIRE(owners.count() == 6);
  std::array<bool, 2640> eligible{}, bought{};
  for (size_t p = 0; p < 198; ++p)
    for (auto tap : owners.plane()->occurrences(p))
      if (tap.weight > 0.)
        eligible.at(tap.key) = true;
  size_t n = 0;
  for (size_t q = 0; q < eligible.size(); ++q)
    if (eligible[q])
      bought[q] = n++ < k;
  REQUIRE(n == 2312);
  REQUIRE(n == owners.plane()->eligible());
  std::array<std::optional<OwnerMask>, 6> masks{};
  std::array<std::vector<Score>, 6> scores{};
  for (size_t t = 0; t < 6; ++t)
    for (auto p : owners.owned(t))
      for (size_t j = 0; j < 8; ++j)
        scores[t].push_back(eligible[8 * p + j] ? tie : Score{});
  Selection selection(frame_id, 1, n, k);
  for (size_t round = 0; !selection.complete; ++round) {
    REQUIRE(round < 26);
    Histogram sum{selection.round};
    for (size_t t = 0; t < 6; ++t)
      sum =
          Combine{}(sum, scan(selection.round, owners, t, scores[t], masks[t]));
    selection.accept(sum, 6);
  }
  for (auto phase : {Phase::Centers, Phase::Priorities, Phase::Direct}) {
    const auto model = cap::layout(phase, 7, 330, k, 2, 2, 3, 3);
    if (phase == Phase::Direct && !k) {
      CHECK(model.bytes() == 0);
      for (const auto& m : masks)
        CHECK(m->count() == 0);
      continue;
    }
    Sink sink(phase, owners, model);
    for (size_t q = 0; q < sink.domain; ++q)
      sink.coverage[q] = phase == Phase::Centers ||
                         (phase == Phase::Priorities ? eligible[q] : bought[q]);
    CHECK_FALSE(sink.complete());
    std::optional<Grant> delayed;
    size_t partial = 0, min_count = sink.domain, max_count = 0;
    for (size_t t = 0; t < 6; ++t) {
      std::array<size_t, 3> keys{};
      size_t count = 0, total = 0;
      auto flush = [&]() {
        if (!count)
          return;
        partial += count < 3;
        const auto g = sink.request(t, count).value();
        sink.send(g, {keys.data(), count});
        if (delayed)
          sink.consume(*delayed);
        delayed = g;
        count = 0;
      };
      for (size_t q = 0; q < sink.domain; ++q) {
        if (sink.owner(q) != t)
          continue;
        if (phase == Phase::Priorities && !eligible[q])
          continue;
        if (phase == Phase::Direct && !masks[t]->selected(q))
          continue;
        ++total;
        keys[count++] = q;
        if (count == 3)
          flush();
      }
      flush();
      min_count = std::min(min_count, total);
      max_count = std::max(max_count, total);
    }
    sink.consume(delayed.value());
    CHECK(sink.complete());
    CHECK(sink.rows == (phase == Phase::Centers  ? 330
                        : phase == Phase::Direct ? k
                                                 : n));
    CHECK(sink.high == 2);
    CHECK(max_count > min_count);
    if (trace_summary())
      std::printf(
          "CAPTURE stage=%zu K=%zu rows=%zu slab=%zu control=%zu high=%zu "
          "partial=%zu "
          "owners=%zu..%zu drained=%zu\n",
          static_cast<size_t>(phase), k, sink.rows, sink.used - Sink::control,
          Sink::control, sink.high, partial, min_count, max_count, sink.live);
  }
}

void priority_transport(std::optional<cap::PriorityLane::Return> held) {
  using R = Lane::Return;
  std::array<uint8_t, 7> coverage{};
  const auto capacity = Lane::required(7, 2);
  CHECK_THROWS_AS(Lane(coverage, capacity - 1, frame_id, 42, 1, 1),
                  std::invalid_argument);
  CHECK_THROWS_AS(Lane::required(std::numeric_limits<size_t>::max(), 2),
                  std::overflow_error);
  CHECK_THROWS_AS(Lane::required(7, std::numeric_limits<size_t>::max()),
                  std::overflow_error);
  Lane lane(coverage, capacity, frame_id, 42, 1, 1);
  std::array<cap::PriorityRow, 7> rows{};
  for (size_t k = 0; k < rows.size(); ++k)
    rows[k] = {{frame_id, k}, priority(tie, k)};
  Lane::Packet body{};
  const auto send = [&](const Grant& g, size_t start) {
    auto bytes = std::span{body}.first(64 + 48 * g.header.count);
    lane.submit(g, std::span{rows}.subspan(start, g.header.count), bytes);
    if (g.header.count == 1) {
      CHECK_THROWS_AS(lane.receive(g, body), std::invalid_argument);
      CHECK_THROWS_AS(lane.receive(g, bytes.first(111)), std::invalid_argument);
    }
    lane.receive(g, bytes);
    CHECK(lane.borrow(g).front().address.key == start);
  };
  const auto a = lane.reserve(8, 3).value();
  const auto b = lane.reserve(9, 3).value();
  CHECK_FALSE(lane.reserve(10, 1));
  CHECK(lane.live_bytes() == 416);
  if (!held) {
    auto first = std::span{rows}.first(3);
    CHECK_THROWS_AS(lane.submit(a, first, std::span{body}.first(207)),
                    std::invalid_argument);
    rows[1].priority[0] = 3;
    CHECK_THROWS_AS(lane.submit(a, first, body), std::invalid_argument);
    rows[1].priority = priority(tie, 1);
    lane.submit(a, first, body);
    CHECK_THROWS_AS(lane.submit(b, first, body), std::invalid_argument);
    CHECK_THROWS_AS(lane.receive(a, std::span{body}.first(207)),
                    std::invalid_argument);
    CHECK_THROWS_AS(lane.receive(a, std::span{body}.first(112)),
                    std::invalid_argument);
    CHECK_THROWS_AS(lane.confirm(a, R::Ack), std::invalid_argument);
    for (size_t i = 0; i < body.size(); ++i) {
      auto bad = body;
      bad[i] ^= 1;
      if (i >= 64)
        put(bad.data() + 56, Lane::digest(std::span{bad}.subspan(64)));
      CHECK_THROWS_AS(lane.receive(a, bad), std::invalid_argument);
    }
    for (size_t i = 0; i < 7; ++i) {
      auto stale = a;
      std::array<uint64_t*, 7> fields{
          &stale.header.binding,      &stale.header.generation,
          &stale.header.attempt,      &stale.header.owner,
          &stale.header.serial,       &stale.header.count,
          &stale.header.version_phase};
      ++*fields[i];
      CHECK_THROWS_AS(lane.receive(stale, body), std::invalid_argument);
      CHECK_THROWS_AS(lane.confirm(stale, R::Producer), std::invalid_argument);
    }
    auto wrong = a;
    wrong.slot = b.slot;
    CHECK_THROWS_AS(lane.receive(wrong, body), std::invalid_argument);
    CHECK(lane.pending(a.slot) == 63);
    CHECK(lane.covered() == 0);
    lane.receive(a, body);
    CHECK_THROWS_AS(lane.receive(a, body), std::invalid_argument);
    lane.cancel();
    CHECK(lane.outstanding() == 1);
    for (auto r :
         {R::Ack, R::Done, R::Data, R::Service, R::Control, R::Producer})
      lane.confirm(a, r);
    CHECK(lane.outstanding() == 0);
    CHECK_FALSE(lane.success());
  } else {
    send(a, 0);
    send(b, 3);
    for (auto r :
         {R::Done, R::Ack, R::Producer, R::Data, R::Service, R::Control})
      if (r != held)
        lane.confirm(a, r);
    for (auto r : {R::Ack, R::Done, R::Data, R::Control, R::Service})
      lane.confirm(b, r);
    CHECK_THROWS_AS(lane.confirm(b, R::Ack), std::invalid_argument);
    CHECK_FALSE(lane.reserve(10, 1));
    CHECK_THROWS_AS(lane.begin(2, 1), std::logic_error);
    lane.confirm(b, R::Producer);
    const auto c = lane.reserve(10, 1).value();
    CHECK(c.slot == b.slot);
    CHECK(lane.live_bytes() == 320);
    send(c, 6);
    CHECK_THROWS_AS(lane.receive(c, body), std::invalid_argument);
    CHECK_THROWS_AS(lane.confirm(b, R::Control), std::invalid_argument);
    for (auto r :
         {R::Producer, R::Data, R::Done, R::Ack, R::Service, R::Control})
      lane.confirm(c, r);
    CHECK(lane.covered() == 7);
    CHECK_FALSE(lane.success());
    CHECK_THROWS_AS(lane.begin(1, 2), std::logic_error);
    lane.confirm(a, *held);
    CHECK(lane.success());
    CHECK_THROWS_AS(lane.confirm(a, *held), std::invalid_argument);
    CHECK_THROWS_AS(lane.begin(1, 1), std::logic_error);
    lane.begin(2, 1);
    const auto fresh = lane.reserve(8, 3).value();
    send(fresh, 0);
    CHECK_THROWS_AS(lane.confirm(a, R::Done), std::invalid_argument);
    lane.confirm(fresh, R::Ack);
    lane.cancel();
    CHECK(lane.covered() == 0);
    CHECK_THROWS_AS(lane.borrow(fresh), std::invalid_argument);
    CHECK_THROWS_AS(lane.begin(3, 1), std::logic_error);
    for (auto r : {R::Data, R::Done, R::Producer, R::Control, R::Service})
      lane.confirm(fresh, r);
    CHECK_FALSE(lane.success());
    lane.begin(2, 2);
    CHECK(lane.live_bytes() == 0);
  }
}
void pressure() {
  const OwnerMask::Layout owners(4, 2, 2);
  const auto model = cap::layout(Phase::Centers, 7, 8, 0, 2, 2, 3, 3);
  Sink sink(Phase::Centers, owners, model);
  sink.coverage[0] = sink.coverage[2] = 1;
  CHECK_THROWS_AS(sink.send(Grant{}, {}), std::logic_error);
  CHECK_THROWS_AS(sink.request(0, 0), std::invalid_argument);
  CHECK_THROWS_AS(sink.request(0, 4), std::invalid_argument);
  CHECK_THROWS_AS(Credits(sink.slots, model, model.bytes() - 1, Phase::Centers,
                          123, 1, 1, 3),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      Credits(sink.slots, model, model.bytes(), Phase::Direct, 123, 1, 1, 3),
      std::invalid_argument);
  CHECK_THROWS_AS(
      Credits(sink.slots, model, model.bytes(), Phase::Centers, 123, 1, 1, 2),
      std::invalid_argument);
  auto a = sink.request(0, 1).value(), b = sink.request(1, 1).value();
  const std::array<size_t, 1> left{0}, right{2};
  CHECK_THROWS_AS(sink.send(a, right), std::logic_error);
  sink.send(a, left);
  sink.send(b, right);
  for (size_t i = 0; i < 100; ++i)
    require_valid(!sink.request(1, 1));
  auto& c = *sink.credits;
  CHECK(c.outstanding() == 2);
  auto stale = a;
  ++stale.header.generation;
  CHECK_THROWS_AS(c.release(stale), std::logic_error);
  stale = a;
  ++stale.header.binding;
  CHECK_THROWS_AS(c.release(stale), std::logic_error);
  sink.consume(b);
  CHECK_THROWS_AS(sink.consume(b), std::logic_error);
  auto local = sink.request(0, 1).value();
  CHECK_THROWS_AS(sink.send(local, left), std::logic_error);
  CHECK_THROWS_AS(c.release(b), std::logic_error);
  sink.copies[a.slot][3][65] ^= 1;
  CHECK_THROWS_AS(sink.consume(a), std::logic_error);
  sink.copies[a.slot][3][65] ^= 1;
  // Matching corrupt copies must still fail the independent checksum.
  for (auto* packet : sink.copies[a.slot])
    packet[80] ^= 1;
  CHECK_THROWS_AS(sink.consume(a), std::logic_error);
  c.cancel();
  --sink.live;  // Local producer stopped. Consumer still owns a.
  c.cancel();
  CHECK(sink.live == c.outstanding());
  CHECK_FALSE(c.producing(local));
  CHECK_THROWS_AS(c.submit(local), std::logic_error);
  CHECK_THROWS_AS(c.acquire(0, 1), std::invalid_argument);
  CHECK(c.outstanding() == 1);
  CHECK_THROWS_AS(
      Credits(sink.slots, model, model.bytes(), Phase::Centers, 123, 1, 2, 3),
      std::logic_error);
  CHECK_THROWS_AS(sink.consume(a), std::logic_error);
  c.release(a);
  --sink.live;
  CHECK_THROWS_AS(c.release(a), std::logic_error);
  CHECK(c.outstanding() == 0);
  sink.credits.emplace(sink.slots, model, model.bytes(), Phase::Centers, 123, 1,
                       2, 3);
  auto& retry = *sink.credits;
  sink.coverage[0] = sink.coverage[2] = 1;
  sink.rows = 0;
  const auto next = sink.request(0, 1).value();
  sink.send(next, left);
  CHECK_THROWS_AS(retry.release(a), std::logic_error);
  CHECK(retry.submitted(next));
  sink.consume(next);
  CHECK_FALSE(sink.complete());
  const auto last = sink.request(1, 1).value();
  sink.send(last, right);
  sink.consume(last);
  CHECK(sink.complete());
  if (trace_summary())
    std::printf(
        "PRESSURE blocked=100 cancelled=2 retryRows=%zu outstanding=%zu\n",
        sink.rows, sink.live);
  CHECK(retry.outstanding() == 0);
}

void bounds() {
  for (auto n : {1UL, 63UL, 64UL})
    CHECK(cap::aligned(n) == 64);
  CHECK(cap::aligned(65) == 128);
  static_assert(alignof(cap::Beam) == 8 && offsetof(cap::Beam, flags) == 112);
  static_assert(alignof(cap::Endpoints) == 8 &&
                offsetof(cap::Endpoints, safe) == 64 &&
                offsetof(cap::Endpoints, flags) == 128);
  static_assert(alignof(cap::PriorityRow) == 8 &&
                offsetof(cap::PriorityRow, padding) == 41);
  static_assert(alignof(cap::Header) == 8 &&
                offsetof(cap::Header, checksum) == 56);
  static_assert(alignof(Credits::Slot) == 64 &&
                offsetof(Credits::Slot, state) == 72);
  if (trace_summary())
    std::printf("CONTROLS sink=%zu credits=%zu slot=%zu grant=%zu layout=%zu\n",
                sizeof(Sink), sizeof(Credits), sizeof(Credits::Slot),
                sizeof(Grant), sizeof(cap::Layout));
  const auto max = std::numeric_limits<size_t>::max();
  CHECK_THROWS_AS(cap::aligned(max), std::overflow_error);
  CHECK_THROWS_AS(cap::layout(Phase::Direct, 7, max, 1, 1, 1, 1, 1),
                  std::overflow_error);
  CHECK_THROWS_AS(cap::layout(Phase::Centers, 7, 1, max / 2, 1, 1, 1, 1),
                  std::invalid_argument);
  CHECK_THROWS_AS(cap::layout(Phase::Centers, 7, 1, 0, max, 1, 1, 1),
                  std::overflow_error);
  CHECK_THROWS_AS(cap::layout(Phase::Centers, 7, 1, 0, 1, 0, 1, 1),
                  std::invalid_argument);
  for (size_t mask = 0; mask < 8; ++mask) {
    const auto center = cap::layout(Phase::Centers, mask, 1, 1, 1, 1, 1, 1);
    CHECK(
        center.stride ==
        ((mask & 5) ? 16UL + (mask & 1 ? 120 : 0) + (mask & 4 ? 136 : 0) : 0));
    CHECK(cap::layout(Phase::Priorities, mask, 1, 1, 1, 1, 1, 1).stride ==
          (mask & 2 ? 48 : 0));
    CHECK(cap::layout(Phase::Direct, mask, 1, 1, 1, 1, 1, 1).stride ==
          (mask & 4 ? 152 : 0));
  }
  std::array<Credits::Slot, 1> one{};
  const auto tiny = cap::layout(Phase::Priorities, 2, 1, 0, 1, 1, 1, 1);
  Credits single(one, tiny, tiny.bytes(), Phase::Priorities, 1, 1, 1, 1);
  auto only = single.acquire(0, 1).value();
  single.submit(only);
  CHECK_FALSE(single.acquire(1, 1));
  single.release(only);
  CHECK(single.outstanding() == 0);
  PhysicalFrame f{};
  f.width = 4096;
  f.height = 3072;
  Snapshot snapshot{};
  snapshot.frame = std::make_shared<PhysicalFrame>(f);
  snapshot.image.emplace();
  snapshot.image->rendering = screen_tiles::Rendering{15};
  snapshot.batch = 16;
  const auto budget = DirectBudget::parse("CountV1 Fraction 1 10");
  for (size_t writers : {1UL, 64UL})
    for (size_t mask : {0UL, 7UL}) {
      snapshot.image->slots = writers;
      snapshot.retention =
          RetentionPlan::bind(*snapshot.image, Operation::Validate,
                              f.decision(budget.limit(f.keys())), mask);
      const auto p = plan_storage(
          f.width, f.height, 32, 70, 0, StencilPolicy::Regenerate,
          StorageModel::Radix, 512, budget, &f, true, 0, &snapshot, 239);
      CHECK(p.slots == 70);
      CHECK(p.lane.credits == (mask ? writers : 0));
      CHECK(p.admit(p.required()) == p.required());
      CHECK_THROWS_AS(p.admit(p.required() - 1), std::invalid_argument);
      if (trace_summary())
        std::printf(
            "LARGE workers=70 writers=%zu mask=%zu arena=%zu plans=%zu "
            "peak=%zu\n",
            writers, mask, p.lane.arena, p.lane.plans, p.required());
    }
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Capture",
                  "[Unit][Parallel]") {
  using Return = cap::PriorityLane::Return;
  SECTION("Sparse priority membership") { sparse_keys(); }
  SECTION("Independent owner discovery") { owner_stream<true>(); }
  SECTION("Discovery rejection and drain") {
    std::array<TileState, 6> tiles{};
    const auto c = screen_tiles::test::inject_margin(tiles);
    cap::DiscoveryTest::malformed(c, tiles);
    cap::DiscoveryTest::producer_faults();
  }
  SECTION("Wide owner discovery") {
    cap::DiscoveryTest::wide<255>();
    cap::DiscoveryTest::wide<256>();
    cap::DiscoveryTest::wide<257>();
  }
  SECTION("Injected owner priorities") { owner_stream(); }
  SECTION("Transactional priority wire validation") {
    priority_transport(std::nullopt);
  }
  SECTION("Withheld data release") { priority_transport(Return::Data); }
  SECTION("Withheld derived control") { priority_transport(Return::Control); }
  SECTION("Withheld service borrow") { priority_transport(Return::Service); }
  SECTION("Capture bounds and pressure") {
    bounds();
    pressure();
    margin(0);
    margin(231);
  }
}
}  // namespace
