// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"

namespace ray_tracing::screen::diffuse {
/// Pure rectangular partition. Tile numbers are independent of placement.
class Partition {
 public:
  Partition(size_t width, size_t height, size_t side);
  size_t count() const { return count_; }
  size_t cells() const { return width_ * height_; }
  size_t width() const { return width_; }
  size_t height() const { return height_; }
  size_t side() const { return side_; }
  Tile rectangle(size_t id) const;
  size_t owner(size_t pixel) const;
  size_t sample_owner(size_t key) const;
  std::vector<size_t> pixels(size_t id, size_t halo = 0) const;
  /// Conservative payload envelope for one active tile, one peer and
  /// sequential delivery. See developer guide for included buffers.
  size_t admission(size_t id, size_t limit) const;

 private:
  size_t width_, height_, side_, columns_, count_;
};

enum class Pass : uint64_t {
  Edges,
  Centers,
  Samples,
  Classes,
  Reverse,
  Direct
};
/// Scene and layout token agreed by both endpoints, never a worker ID.
struct Route {
  uint64_t configuration, generation;
  Pass pass;
  uint64_t source, destination, chunk;
  bool operator==(const Route&) const = default;
};
/// Local homogeneous-process encoding. All fields are owned by the packet.
struct Packet {
  Route route;
  std::vector<std::byte> bytes;
  size_t size() const { return sizeof(Route) + bytes.size(); }
};
struct Mixture {
  double denominator, mixed;
};
/// Key lists are agreed before delivery. Each chunk contains exactly its
/// requested keys in order. A zero-length chunk still requires a receipt.
struct Chunk {
  Route route;
  std::vector<size_t> keys;
};
/// One pass of one destination. Chunks may arrive in any order.
/// Only one packet need be resident. Values follow the input key order.
class Receipts {
 public:
  Receipts(const Partition& layout, Route destination,
           std::span<const size_t> keys, size_t chunk_size);
  const std::vector<Chunk>& requests() const { return requests_; }
  /// Payload of the nested request, scatter and receipt arrays, in bytes.
  size_t storage(bool reserved) const {
    auto bytes = [reserved](const auto& v) {
      return (reserved ? v.capacity() : v.size()) * sizeof(*v.data());
    };
    size_t result =
        bytes(requests_) + bytes(indices_) +
        ((reserved ? received_.capacity() : received_.size()) + 7) / 8;
    for (size_t i = 0; i < requests_.size(); ++i)
      result += bytes(requests_[i].keys) + bytes(indices_[i]);
    return result;
  }
  bool ready() const { return missing_ == 0; }
  Route first_missing() const;
  static Packet pack(const Chunk& request, std::span<const std::byte> values);
  void accept(const Packet& packet, std::span<std::byte> output);

 private:
  std::vector<Chunk> requests_;
  std::vector<std::vector<size_t>> indices_;
  std::vector<bool> received_;
  size_t missing_, count_;
};
/// Lossless, separate arrays for a parked stencil. Keys here are local
/// indices only. Global physical IDs remain in Stencil::keys().
class PackedTaps {
 public:
  PackedTaps(std::span<const SphericalOccurrence> entries, size_t key_count);
  size_t bytes(bool reserved) const;
  void unpack(size_t offset, std::span<SphericalOccurrence> result) const;

 private:
  std::vector<uint16_t> narrow_{};
  std::vector<uint32_t> wide_{};
  std::vector<double> weights_{};
};

/// Raw geometry scoped to a set of output pixels. Taps retain all aliases.
/// Key indices refer to the sorted unique physical keys of this stencil.
class Stencil {
 public:
  Stencil(const Partition& layout, std::span<const size_t> pixels,
          bool use_template = false);
  /// Invalidates raw tap spans. Returns additional conversion capacity.
  size_t compact();
  /// Decode at most one row. The caller owns scratch for packed rows.
  std::span<const SphericalOccurrence> taps(
      size_t row, std::span<SphericalOccurrence> scratch) const;
  /// Construction scratch estimate excluding node links and allocator slack.
  size_t scratch_bytes() const { return scratch_bytes_; }
  const std::vector<size_t>& keys() const { return keys_; }
  const std::vector<size_t>& pixels() const { return pixels_; }
  std::span<const SphericalOccurrence> taps(size_t row) const;
  Mixture mixture(size_t row, std::span<const SourceAssessment> classes) const;
  Pixel filter(size_t row, std::span<const std::optional<Colors>> light) const;
  size_t storage() const;
  size_t logical_bytes() const {
    return sizeof(size_t) * (keys_.size() + pixels_.size() + offsets_.size()) +
           sizeof(SphericalOccurrence) * entries_.size() +
           (packed_ ? packed_->bytes(false) : 0);
  }

 private:
  std::optional<PackedTaps> packed_{};
  size_t scratch_bytes_ = 0;
  SphericalFilter geometry_;
  std::vector<size_t> pixels_, keys_, offsets_;
  std::vector<SphericalOccurrence> entries_;
};
std::array<size_t, 4> neighbors(const Partition& layout, size_t pixel);
/// One center and its outgoing edges in left, right, up, down order.
Score donor_score(const Center& center, const std::array<Center, 4>& edges);
Prediction reconstruct(const Partition& layout, size_t key,
                       const Center& center);
/// Merge an ordered reverse row, ignoring taps not owned by this tile.
/// Caller supplies the global target order, including polar preimages.
void transpose_row(const Partition& layout, size_t owner, size_t pixel,
                   std::span<const SphericalOccurrence> taps,
                   std::span<const size_t> keys, Mixture mixture,
                   std::span<Score> scores, bool boundary_only);
/// Project a completed reply onto all local uses. Failed execution is an error.
std::optional<Colors> replacement(const Reply<Terminal>& row);
}  // namespace ray_tracing::screen::diffuse
