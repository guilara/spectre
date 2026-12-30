// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace screen_tiles::capture {
/// Serialized, node-local Refinement stream. A grant authorizes one immutable
/// snapshot. No references into caller storage survive submit. The caller must
/// keep this lane and its exclusive coverage workspace alive through drain.
/// No transition waits for another worker. Missing returns pin the slot.
class PriorityLane {
 public:
  static constexpr size_t slots = 2, chunk = 3, header = 64, stride = 48;
  static constexpr uint8_t member = 0x80;
  using Packet = std::array<uint8_t, header + chunk * stride>;
  enum class Return : unsigned {
    Done = 1,
    Ack = 2,
    Producer = 4,
    Service = 8,
    Data = 16,
    Control = 32
  };

  // Limits for the direct explicit-message adapter, including envelope and
  // allocator header. One queued transfer and one parked object. Reserve an
  // independent packet-sized control tail per eligible nonthreaded worker.
  static constexpr size_t message_limit = 512;
  static size_t required(size_t keys, size_t workers) {
    using retention::add;
    using retention::multiply;
    const auto plan = storage(keys);
    const auto tails = multiply(workers, message_limit);
    if (workers != 2 || sizeof(PriorityLane) > plan.descriptors + plan.flight ||
        add(multiply(slots, message_limit), tails) > plan.control - 64)
      throw std::invalid_argument("Unbacked priority transport");
    return plan.bytes();
  }

  PriorityLane(std::span<uint8_t> coverage, size_t capacity, uint64_t frame,
               uint64_t binding, uint64_t generation, uint64_t attempt,
               std::span<const uint8_t> owners = {},
               std::optional<size_t> sealed_count = {})
      : coverage_(coverage),
        owners_(owners),
        frame_(frame),
        binding_(binding),
        expected_(sealed_count.value_or(coverage.size())),
        marker_(sealed_count ? member : 0) {
    check(!sealed_count || (owners.empty() && expected_ <= coverage.size()));
    // Optional immutable map, disjoint from coverage, alive through drain.
    // Zero denotes a hole. All other entries encode one plus the owner.
    if (!owners.empty()) {
      check(owners.size() == coverage.size());
      expected_ -= static_cast<size_t>(
          std::count(owners.begin(), owners.end(), uint8_t{0}));
    }
    if (capacity < required(coverage.size(), slots))
      throw std::invalid_argument("Insufficient priority capacity");
    begin(generation, attempt);
  }
  PriorityLane(const PriorityLane&) = delete;
  PriorityLane& operator=(const PriorityLane&) = delete;

  void begin(uint64_t generation, uint64_t attempt) {
    if (!generation || !attempt || (credits_ && outstanding()) ||
        generation < generation_ ||
        (generation == generation_ && attempt <= attempt_))
      throw std::logic_error("Invalid priority epoch");
    const auto plan = storage(coverage_.size());
    credits_.emplace(table_, plan, plan.bytes(), Phase::Priorities, binding_,
                     generation, attempt, chunk);
    generation_ = generation;
    attempt_ = attempt;
    covered_ = 0;
    clear_progress();
  }

  std::optional<Grant> reserve(size_t owner, size_t count) {
    return credits_->acquire(owner, count);
  }

  // Wire v1 uses little-endian words, except the opaque radix digits.
  // The ticket (including slot) is carried independently by the transport.
  void submit(const Grant& g, std::span<const PriorityRow> rows,
              std::span<uint8_t> body) {
    check(credits_->producing(g) && rows.size() == g.header.count &&
          body.size() == extent(g));
    for (size_t i = 0; i < rows.size(); ++i) {
      const auto& row = rows[i];
      check(row.address.frame == frame_ && row.address.key < coverage_.size() &&
            (owners_.empty() ||
             (g.header.owner < 255 &&
              owners_[row.address.key] == g.header.owner + 1)) &&
            coverage_[row.address.key] == marker_ && valid(row));
      for (size_t j = 0; j < i; ++j)
        check(rows[j].address.key != row.address.key);
    }
    auto& cell = cells_[g.slot];
    cell = {};
    std::copy(rows.begin(), rows.end(), cell.source.begin());
    size_t pos = 0;
    for (const auto word : fields(g.header)) {
      put(body, pos, word);
      pos += 8;
    }
    pos = header;
    for (const auto& row : rows) {
      put(body, pos, row.address.frame);
      put(body, pos + 8, row.address.key);
      std::copy(row.priority.begin(), row.priority.end(),
                body.data() + pos + 16);
      std::fill_n(body.data() + pos + 41, 7, 0);
      pos += stride;
    }
    put(body, 56, digest(body.subspan(header)));
    credits_->submit(g);
    for (const auto& row : rows)
      coverage_[row.address.key] |= 1;
    cell.pending = all_returns;
  }

  // Validate against the independently retained source, including the exact
  // score digits. No externally visible change on corrupt or stale delivery.
  void receive(const Grant& g, std::span<const uint8_t> body) {
    auto& cell = active(g);
    check(!cell.received && body.size() == extent(g));
    size_t pos = 0;
    for (const auto word : fields(g.header)) {
      check(get(body, pos) == word);
      pos += 8;
    }
    check(get(body, 56) == digest(body.subspan(header)));
    pos = header;
    for (size_t i = 0; i < g.header.count; ++i) {
      const auto& expected = cell.source[i];
      const auto row = body.subspan(pos, stride);
      check(get(row, 0) == expected.address.frame &&
            get(row, 8) == expected.address.key &&
            std::equal(expected.priority.begin(), expected.priority.end(),
                       row.data() + 16) &&
            std::all_of(row.begin() + 41, row.end(),
                        [](uint8_t v) { return v == 0; }));
      pos += stride;
    }
    check(pos == body.size());
    // The verified snapshot is also the decoded view. Keep it immutable
    // through both borrows, even if the envelope has already been deleted.
    cell.received = true;
  }

  std::span<const PriorityRow> borrow(const Grant& g) {
    const auto& cell = active(g);
    check(cell.received && (cell.pending & bit(Return::Service)) &&
          !cancelled());
    return {cell.source.data(), static_cast<size_t>(g.header.count)};
  }

  // Data and Control mean delete has returned on the exclusive receiver.
  // Control covers the entire derived chain including the final notification.
  // Ack records successful consumption, independently of retained references.
  void confirm(const Grant& g, Return evidence) {
    auto& cell = active(g);
    const auto flag = bit(evidence);
    check(std::has_single_bit(flag) && (cell.pending & flag) &&
          (cell.received || (marker_ && cancelled()) ||
           evidence == Return::Done || evidence == Return::Producer));
    if (evidence == Return::Ack && !cancelled()) {
      for (size_t i = 0; i < g.header.count; ++i)
        coverage_[cell.source[i].address.key] = marker_ | 2;
      covered_ += g.header.count;
    }
    cell.pending &= ~flag;
    if (!cell.pending)
      credits_->release(g);
  }

  // No outstanding external producing borrow: reserve loans no storage.
  void cancel() {
    credits_->cancel();
    covered_ = 0;
    clear_progress();
  }
  bool cancelled() const { return credits_->cancelled(); }
  bool submitted(const Grant& g) const { return credits_->submitted(g); }
  size_t outstanding() const { return credits_->outstanding(); }
  size_t covered() const { return covered_; }
  bool success() const {
    return !cancelled() && !outstanding() && covered_ == expected_;
  }
  unsigned pending(size_t slot) const { return cells_.at(slot).pending; }
  size_t live_bytes() const {
    size_t result = 0;
    for (const auto& slot : table_)
      if (slot.state != Credits::State::Free)
        result += extent(slot.grant);
    return result;
  }
  static uint64_t digest(std::span<const uint8_t> rows) {
    uint64_t value = 14695981039346656037ULL;
    for (const auto byte : rows)
      value = (value ^ byte) * 1099511628211ULL;
    return value;
  }

 private:
  // In the sealed mode only progress bits belong to the lane. Cancellation
  // still requires negative completion and every physical handback.
  void clear_progress() {
    if (marker_ == 0) {
      std::fill(coverage_.begin(), coverage_.end(), 0);
      return;
    }
    for (auto& b : coverage_)
      b &= marker_;
  }
  struct alignas(64) Cell {
    std::array<PriorityRow, chunk> source{};
    unsigned pending = 0;
    bool received = false;
  };
  static constexpr unsigned all_returns = 63;
  static unsigned bit(Return r) { return static_cast<unsigned>(r); }
  static void check(bool ok) {
    if (!ok)
      throw std::invalid_argument("Invalid priority delivery or return");
  }
  static Layout storage(size_t keys) {
    return layout(Phase::Priorities, retention::Refinement,
                  retention::add(keys, 7) / 8, 0, slots, slots, chunk, chunk);
  }
  static size_t extent(const Grant& g) {
    return header + stride * g.header.count;  // Only after exact grant lookup.
  }
  Cell& active(const Grant& g) {
    const auto& slot = table_.at(g.slot);
    check(slot.grant == g && (slot.state == Credits::State::Submitted ||
                              slot.state == Credits::State::Cancelling));
    return cells_[g.slot];
  }
  static std::array<uint64_t, 7> fields(const Header& h) {
    return {h.version_phase, h.binding, h.generation, h.attempt,
            h.owner,         h.serial,  h.count};
  }
  static void put(std::span<uint8_t> out, size_t pos, uint64_t v) {
    for (size_t i = 0; i < 8; ++i)
      out[pos + i] = static_cast<uint8_t>(v >> (8 * i));
  }
  static uint64_t get(std::span<const uint8_t> in, size_t pos) {
    uint64_t value = 0;
    for (size_t i = 0; i < 8; ++i)
      value |= uint64_t{in[pos + i]} << (8 * i);
    return value;
  }
  static bool valid(const PriorityRow& row) {
    const auto& p = row.priority;
    const auto word = [&p](size_t pos) {
      uint64_t v = 0;
      for (size_t i = 0; i < 8; ++i)
        v = (v << 8) | p[pos + i];
      return v;
    };
    const auto first = std::bit_cast<double>(~word(1));
    const auto influence = std::bit_cast<double>(~word(9));
    return p[0] <= 2 && std::isfinite(first) && !std::signbit(first) &&
           (p[0] != 2 || first == 0.) && std::isfinite(influence) &&
           influence > 0. && word(17) == row.address.key &&
           std::all_of(row.padding.begin(), row.padding.end(),
                       [](uint8_t v) { return v == 0; });
  }

  std::span<uint8_t> coverage_;
  std::span<const uint8_t> owners_;
  uint64_t frame_, binding_, generation_ = 0, attempt_ = 0;
  size_t expected_, covered_ = 0;
  uint8_t marker_;
  std::array<Credits::Slot, slots> table_{};
  std::array<Cell, slots> cells_{};
  std::optional<Credits> credits_;
};
}  // namespace screen_tiles::capture
