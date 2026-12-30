// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"

namespace screen_tiles {
/// Packed in rectangle order. The bit number is the physical C8 slot.
class OwnerMask {
 public:
  using Layout = ray_tracing::screen::diffuse::Partition;
  using Bytes = std::vector<uint8_t>;
  OwnerMask(Layout layout, size_t owner, Bytes bytes);
  static size_t payload_size(const Layout& layout, size_t owner);
  static Bytes extract(const Layout& layout, size_t owner,
                       std::span<const size_t> global);
  bool selected(size_t q) const;
  /// Inverse of the local score and decision byte index.
  size_t center_at(size_t local) const;
  size_t count() const;
  const Bytes& bytes() const { return bytes_; }
  /// Bind the payload to the frame, epoch and logical partition.
  uint64_t checksum(size_t frame, size_t generation) const;
  Bytes take() &&;

 private:
  Layout layout_;
  size_t owner_;
  Bytes bytes_;
  std::vector<size_t> owned_{};
};
}  // namespace screen_tiles
