// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"

namespace screen_tiles::stars {
namespace diffuse = ray_tracing::screen::diffuse;
struct Counts {
  size_t visible, centers, sites, eligible, purchases, tiles;
  size_t center_bytes, retained_bytes, correction_bytes, heap_bytes,
      score_bytes;
};
struct Address {
  size_t owner, local, slot;
};
/// Global native keys. Owner is a native Partition tile, independent of PE.
class SamplePlan {
 public:
  explicit SamplePlan(Detector detector, size_t side = 32);
  const diffuse::Partition& layout() const { return layout_; }
  Detector detector() const { return detector_; }
  stellar::Box output() const;
  stellar::Box context() const;
  stellar::Box donors() const;
  Counts counts() const;
  /// Dense output tile ordinal to clipped native output rectangle.
  stellar::Box tile(size_t ordinal) const;
  std::array<double, 2> position(size_t q) const;
  ray_tracing::ScreenDirection direction(double x, double y) const;
  bool eligible(size_t q) const;
  // Mesh enumeration order is y,x,slot even for exterior keys.
  size_t site_rank(size_t q) const;
  size_t site_key(size_t rank) const;
  Address address(size_t q) const;
  size_t key(Address a) const;
  /// Stream signed cells in row-major order. nullopt means outside the plan.
  void visit(stellar::Box box,
             const std::function<void(int, int, std::optional<size_t>)>&
                 receive) const;
  // Enumerate a native owner's donor slots without repeated inverse searches.
  void owned(size_t owner,
             const std::function<void(Address, size_t)>& receive) const;
  /// At most 512 signed center requests. Deduplicate before delivery.
  void neighbors(std::span<const std::array<int, 2>> requests,
                 const std::function<void(int, int, std::optional<size_t>)>&
                     receive) const;
  size_t grant_owner(size_t center) const;

 private:
  Detector detector_;
  diffuse::Partition layout_;
};

using Centers = std::function<const diffuse::Center&(size_t)>;
struct Purchases {
  Detector detector;
  std::vector<stellar::Id> keys;
  std::optional<stellar::Id> cutoff;
  std::optional<Priority> threshold;
  OwnerMask choices(const SamplePlan& plan, size_t owner) const;
};
Purchases select(const SamplePlan&, const Centers&);
stellar::Primary primary(const diffuse::Center&);
stellar::Answer prediction(const SamplePlan&, size_t q, const diffuse::Center&);
using Ordinary = diffuse::Reply<diffuse::Terminal>;
/// After the global Rays join. The ordered replies and primary records must
/// remain immutable and alive through the last use of this view.
class JoinedSamples {
 public:
  JoinedSamples(SamplePlan plan, Centers centers, const Purchases& mask,
                std::span<const Ordinary> replies);
  const diffuse::Center& center(size_t p) const;
  const Ordinary* replacement(size_t q) const;
  stellar::Site site(size_t q, const stellar::Reply* retained = nullptr) const;

 private:
  SamplePlan plan_;
  Centers centers_;
  std::span<const Ordinary> replies_;
};
}  // namespace screen_tiles::stars
