// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"

#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace screen_tiles::capture {
using retention::add;
using retention::multiply;

size_t aligned(size_t bytes) { return add(bytes, 63) & ~size_t{63}; }

size_t Layout::bytes() const {
  return add(add(scratch, flight),
             add(add(coverage, descriptors), add(writer, control)));
}

Layout layout(Phase phase, uint64_t mask, size_t centers, size_t purchased,
              size_t active, size_t credits, size_t batch, size_t chunk) {
  if (mask > 7 || !centers || !active || credits > active || credits > 64 ||
      !batch || batch > 64 || !chunk || chunk > 512 ||
      purchased > multiply(8, centers))
    throw std::invalid_argument("Invalid capture layout");
  Layout result;
  result.phase = phase;
  result.chunk = chunk;
  const bool endpoints = mask & retention::Endpoints;
  switch (phase) {
    case Phase::Centers:
      if (!(mask & retention::Beam) && !endpoints)
        return {};
      result.stride = sizeof(Address) +
                      (mask & retention::Beam ? sizeof(Beam) : 0) +
                      (endpoints ? sizeof(Endpoints) : 0);
      break;
    case Phase::Priorities:
      if (!(mask & retention::Refinement))
        return {};
      result.stride = sizeof(PriorityRow);
      batch = chunk;
      break;
    case Phase::Direct:
      if (!endpoints || !purchased)
        return {};
      result.stride = sizeof(Address) + sizeof(Endpoints);
      break;
    default:
      throw std::invalid_argument("Unknown capture phase");
  }
  if (!credits)
    throw std::invalid_argument("Capture requires a credit");
  result.packet = aligned(add(sizeof(Header), multiply(chunk, result.stride)));
  result.scratch = multiply(active, aligned(multiply(batch, result.stride)));
  result.flight = multiply(multiply(4, credits), result.packet);
  result.coverage =
      aligned(phase == Phase::Centers ? centers : multiply(8, centers));
  result.descriptors = multiply(credits, sizeof(Credits::Slot));
  // One shared writer, one readback buffer and a rolling index/checksum page.
  result.writer = add(multiply(2, result.packet), 4096);
  // Fixed control and cancellation workspace plus one slab allocation
  // allowance.
  result.control = 4096 + 64;
  return result;
}

Credits::Credits(std::span<Slot> slots, const Layout& storage, size_t capacity,
                 Phase phase, uint64_t binding, uint64_t generation,
                 uint64_t attempt, size_t chunk)
    : slots_(slots),
      next_{0x100 | static_cast<uint64_t>(phase),
            binding,
            generation,
            attempt,
            0,
            0,
            0,
            0},
      chunk_(chunk) {
  if (storage.bytes() > capacity ||
      storage.flight != multiply(multiply(4, slots.size()), storage.packet) ||
      storage.writer != add(multiply(2, storage.packet), 4096) ||
      !storage.scratch || !storage.coverage || storage.control != 4160 ||
      storage.phase != phase || storage.chunk != chunk ||
      storage.descriptors != slots.size_bytes() || !storage.stride ||
      storage.packet !=
          aligned(add(sizeof(Header), multiply(chunk, storage.stride))))
    throw std::invalid_argument("Capture credit lacks backing storage");
  if (slots.empty() || slots.size() > 64 || !chunk || chunk > 512 ||
      !generation || !attempt || phase < Phase::Centers ||
      phase > Phase::Direct)
    throw std::invalid_argument("Invalid capture credits");
  for (const auto& slot : slots_)
    if (slot.state != State::Free)
      throw std::logic_error("Undrained capture credit");
}

std::optional<Grant> Credits::acquire(size_t owner, size_t count) {
  if (cancelled_ || !count || count > chunk_)
    throw std::invalid_argument("Invalid capture request");
  for (size_t i = 0; i < slots_.size(); ++i) {
    auto& slot = slots_[i];
    if (slot.state != State::Free)
      continue;
    next_.serial = add(next_.serial, 1);
    next_.owner = owner;
    next_.count = count;
    slot.grant = {next_, i};
    slot.state = State::Producing;
    ++outstanding_;
    return slot.grant;
  }
  return {};
}

bool Credits::producing(const Grant& grant) const {
  return grant.slot < slots_.size() && slots_[grant.slot].grant == grant &&
         slots_[grant.slot].state == State::Producing;
}
bool Credits::submitted(const Grant& grant) const {
  return grant.slot < slots_.size() && slots_[grant.slot].grant == grant &&
         slots_[grant.slot].state == State::Submitted;
}
void Credits::submit(const Grant& grant) {
  if (!producing(grant))
    throw std::logic_error("Invalid capture submission");
  slots_[grant.slot].state = State::Submitted;
}
void Credits::cancel() {
  cancelled_ = true;
  for (auto& slot : slots_) {
    if (slot.state == State::Producing) {
      slot.state = State::Free;
      --outstanding_;
    } else if (slot.state == State::Submitted) {
      slot.state = State::Cancelling;
    }
  }
}
void Credits::release(const Grant& grant) {
  if (grant.slot >= slots_.size())
    throw std::logic_error("Unknown capture slot");
  auto& slot = slots_[grant.slot];
  if (slot.grant != grant ||
      (slot.state != State::Submitted && slot.state != State::Cancelling))
    throw std::logic_error("Stale or duplicate capture release");
  slot.state = State::Free;
  --outstanding_;
}
}  // namespace screen_tiles::capture
