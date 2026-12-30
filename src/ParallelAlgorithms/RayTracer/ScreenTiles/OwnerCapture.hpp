// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"

namespace ray_tracing {
struct EventSample;
}
namespace screen_tiles {
struct Record;
struct TileState;

namespace capture {
/// Borrowed only for the duration of one owner call. The caller must
/// reserve the grant before producing the sample and submit after success.
struct Destination {
  const Credits& credits;
  Grant grant;
  uint64_t frame, binding, generation, attempt, mask;
  size_t owner;
  std::span<uint8_t> storage;
  void check(Phase phase) const;
  void copy_priority(size_t key, const Score& score) const;
};

/// Consume the validated launch result before the caller retires it.
/// Public tasks supply no destination.
void commit(Record& record, const ray_tracing::EventSample& sample, size_t key,
            bool center, bool fail, const Destination* destination = nullptr);

/// Resume a frozen owner in local score order. Cursor counts all C8 slots,
/// including holes. Return by value so no workspace borrow crosses a pause.
std::optional<PriorityRow> next_priority(const TileState& state, size_t tile,
                                         size_t generation, size_t attempt,
                                         uint64_t frame, uint64_t binding,
                                         size_t& cursor);

/// Call after global selection succeeds and before starting Rays.
void final_scores(const TileState& state, size_t tile, size_t generation,
                  const std::function<void(size_t, const Score&)>& visit);
}  // namespace capture
}  // namespace screen_tiles
