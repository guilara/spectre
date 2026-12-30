// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>

namespace screen_tiles::capture {
/// Internal v1 staging records. Never persist native struct bytes.
enum class Phase : uint64_t { Centers = 1, Priorities = 2, Direct = 3 };
struct Address {
  uint64_t frame, key;
};
struct Beam {
  std::array<std::array<double, 7>, 2> columns;
  uint64_t flags;
};
struct Endpoints {
  std::array<double, 8> event, safe;
  uint64_t flags;
};
struct PriorityRow {
  Address address;
  std::array<uint8_t, 25> priority;
  std::array<uint8_t, 7> padding{};
};
struct CenterRow {
  Address address;
  Beam beam;
  Endpoints endpoints;
};
struct Header {
  uint64_t version_phase, binding, generation, attempt, owner, serial, count,
      checksum;
  bool operator==(const Header&) const = default;
};
static_assert(sizeof(Address) == 16 && sizeof(Beam) == 120 &&
              sizeof(Endpoints) == 136 && sizeof(Header) == 64);
static_assert(alignof(CenterRow) == 8 && sizeof(CenterRow) == 272 &&
              offsetof(CenterRow, endpoints) == 136 &&
              sizeof(PriorityRow) == 48 &&
              offsetof(PriorityRow, priority) == 16);

struct Layout {
  Phase phase{};
  size_t chunk = 0;
  size_t stride = 0, packet = 0, scratch = 0, flight = 0;
  size_t coverage = 0, descriptors = 0, writer = 0, control = 0;
  size_t bytes() const;
};

size_t aligned(size_t bytes);
/// The domain is C for centers and 8C for either C8 stream, including holes.
Layout layout(Phase phase, uint64_t mask, size_t centers, size_t purchased,
              size_t active, size_t credits, size_t batch, size_t chunk);

struct Grant {
  Header header;
  size_t slot;
  bool operator==(const Grant&) const = default;
};

/// One serialized control context per stage. Caller owns the fixed slot table.
/// Use the layout returned by layout() and an exclusive arena. Retry with a
/// fresh attempt only after drain. Local cancellation requires quiesced
/// producers. Release a submitted grant only on confirmed handback.
class Credits {
 public:
  enum class State { Free, Producing, Submitted, Cancelling };
  struct alignas(64) Slot {
    Grant grant{};
    State state = State::Free;
  };
  Credits(std::span<Slot> slots, const Layout& storage, size_t capacity,
          Phase phase, uint64_t binding, uint64_t generation, uint64_t attempt,
          size_t chunk);
  Credits(const Credits&) = delete;
  Credits& operator=(const Credits&) = delete;
  std::optional<Grant> acquire(size_t owner, size_t count);
  void submit(const Grant& grant);
  /// A submitted slot remains pinned until the consumer confirms release.
  void cancel();
  void release(const Grant& grant);
  size_t outstanding() const { return outstanding_; }
  bool cancelled() const { return cancelled_; }
  bool producing(const Grant& grant) const;
  bool submitted(const Grant& grant) const;

 private:
  std::span<Slot> slots_;
  Header next_;
  size_t chunk_, outstanding_ = 0;
  bool cancelled_ = false;
};
static_assert(sizeof(Credits::Slot) == 128);
}  // namespace screen_tiles::capture
