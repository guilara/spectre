// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <stdexcept>
#include <utility>

namespace screen_tiles {
size_t OwnerMask::payload_size(const Layout& layout, size_t owner) {
  if (layout.cells() > std::numeric_limits<size_t>::max() / 8)
    throw std::invalid_argument("C8 index overflow");
  if (layout.plane())
    return layout.owned(owner).size();
  const auto r = layout.rectangle(owner);
  return r.width * r.height;
}

OwnerMask::OwnerMask(Layout layout, size_t owner, Bytes bytes)
    : layout_(layout), owner_(owner), bytes_(std::move(bytes)) {
  if (layout.plane())
    owned_ = layout.owned(owner);
  if (bytes_.size() != payload_size(layout, owner))
    throw std::invalid_argument("Wrong owner mask size");
}

OwnerMask::Bytes OwnerMask::extract(const Layout& layout, size_t owner,
                                    std::span<const size_t> global) {
  static_assert(sizeof(size_t) == 8);
  const auto n = payload_size(layout, owner);
  if (global.size() != (layout.cells() + 7) / 8)
    throw std::invalid_argument("Wrong frame mask size");
  Bytes result(n);
  const auto owned = layout.owned(owner);
  for (size_t i = 0; i < n; ++i) {
    const auto p = owned[i];
    result[i] = static_cast<uint8_t>(global[p / 8] >> (8 * (p % 8)));
  }
  return result;
}

size_t OwnerMask::center_at(size_t local) const {
  if (local >= bytes_.size())
    throw std::out_of_range("Nonlocal center index");
  if (layout_.plane())
    return owned_.at(local);
  const auto r = layout_.rectangle(owner_);
  return (r.y + local / r.width) * layout_.width() + r.x + local % r.width;
}

bool OwnerMask::selected(size_t q) const {
  if (layout_.sample_owner(q) != owner_)
    throw std::invalid_argument("Nonlocal C8 decision");
  const auto r = layout_.rectangle(owner_);
  const size_t p = q / 8;
  const auto i =
      layout_.plane()
          ? size_t(std::lower_bound(owned_.begin(), owned_.end(), p) -
                   owned_.begin())
          : (p / layout_.width() - r.y) * r.width + p % layout_.width() - r.x;
  return (bytes_.at(i) & (1U << (q % 8))) != 0;
}

size_t OwnerMask::count() const {
  size_t n = 0;
  for (auto b : bytes_)
    n += static_cast<size_t>(std::popcount(b));
  return n;
}

uint64_t OwnerMask::checksum(size_t frame, size_t generation) const {
  uint64_t hash = 14695981039346656037ULL;
  for (auto x : {frame, generation, layout_.width(), layout_.height(),
                 layout_.side(), owner_})
    hash = (hash ^ x) * 1099511628211ULL;
  for (auto x : bytes_)
    hash = (hash ^ x) * 1099511628211ULL;
  return hash;
}
OwnerMask::Bytes OwnerMask::take() && { return std::move(bytes_); }
}  // namespace screen_tiles
