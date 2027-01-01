// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"

namespace screen_tiles {
/// Fixed-count decision contract. No prices or ordinary outcomes.
struct FramePlan {
  ray_tracing::ObserverState observer{};
  double spin{};
  size_t pilot{}, count{};
  DirectBudget budget{};
  size_t side = 64, batch = 1;
  Ids costs{};
  uint64_t order{}, prefix{}, mask{}, scores{};
  bool distributed = false;
  std::optional<std::array<uint64_t, 2>> expected{};
  Snapshot snapshot{};
  size_t width() const { return snapshot.frame ? snapshot.frame->width : 256; }
  size_t height() const {
    return snapshot.frame ? snapshot.frame->height : 128;
  }
  size_t population() const {
    return snapshot.frame ? snapshot.frame->centers() : width() * height();
  }
  static FramePlan parse(const Config& c, const std::string& text);
  static FramePlan read(const Config& c);
};

/// Owner service switches from centers to terminals at the render barrier.
struct LiveFrame {
  FramePlan plan;
  Results records{};
  std::shared_ptr<const Results> centers{};
  std::set<std::tuple<Stream, size_t, size_t>> served{};
  Ids pending{};
  std::optional<OwnerMask> mask{};
  size_t cursor = 0;
  std::shared_ptr<Replay> replay{};
  size_t actions = 0;
  double started = 0., busy = 0., longest = 0.;
  size_t completed_centers = 0;
  bool selected(size_t q) const;
  void authorize(const Message& msg, size_t tile);
  const std::vector<double>& payload(size_t key, Stream stream) const;
};

/// Small-frame serial sorter. Only compact scores leave the geometry owners.
struct FrameRanking {
  FramePlan plan;
  std::vector<ray_tracing::screen::diffuse::Score> scores{};
  Ids received{}, mask{};
  explicit FrameRanking(FramePlan input);
  Message collect(const Message& msg);
  void freeze(size_t generation);
};
}  // namespace screen_tiles
