// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdint>
#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace ray_tracing::screen {
/// Shared Sobol cells, seed 7562000, replicate zero. Key = 8*cell + slot.
struct C8 {
  size_t width, height;
  bool panorama;
  double focal;
  size_t size() const;
  Point position(uint64_t key) const;
  std::vector<Point> positions(uint64_t first, size_t count,
                               int threads = 1) const;
  double solid_angle(size_t x, size_t y) const;
};

struct Launch {
  uint64_t key;
  size_t parent;
  Point offset;
  bool rolled;
};

/// Calibrated camera-frame transforms for the frozen 4K projections.
/// Keys identify the actual ordinary sessions, including camera orientation.
struct LaunchEncoder {
  C8 grid;
  std::string primary, polar;
  std::vector<Launch> encode(const std::vector<uint64_t>& keys,
                             int threads = 1) const;
  const std::string& identity(bool rolled) const;
};
}  // namespace ray_tracing::screen
