// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityLane.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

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
    std::printf(
        "CAPTURE stage=%zu K=%zu rows=%zu slab=%zu control=%zu high=%zu "
        "partial=%zu "
        "owners=%zu..%zu drained=%zu\n",
        static_cast<size_t>(phase), k, sink.rows, sink.used - Sink::control,
        Sink::control, sink.high, partial, min_count, max_count, sink.live);
  }
}

void priority_transport(std::optional<cap::PriorityLane::Return> held) {
  using Lane = cap::PriorityLane;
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
      std::printf(
          "LARGE workers=70 writers=%zu mask=%zu arena=%zu plans=%zu "
          "peak=%zu\n",
          writers, mask, p.lane.arena, p.lane.plans, p.required());
    }
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Capture",
                  "[Unit][Parallel]") {
  using Return = cap::PriorityLane::Return;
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
