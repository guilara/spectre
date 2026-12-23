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
  /// Total number of samples over all cells.
  size_t size() const;
  /// Continuous output pixel coordinates for one global key.
  Point position(uint64_t key) const;
  /// Return count samples in ascending key order starting at first.
  std::vector<Point> positions(uint64_t first, size_t count,
                               int threads = 1) const;
  /// Solid angle in steradians of pixel (x,y).
  double solid_angle(size_t x, size_t y) const;
};

/// Parent pixel and center-relative offset in the selected camera.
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
  /// Encode ordinary launches in input key order.
  std::vector<Launch> encode(const std::vector<uint64_t>& keys,
                             int threads = 1) const;
  /// Borrow the polar session key if rolled, otherwise the primary key.
  const std::string& identity(bool rolled) const;
};
}  // namespace ray_tracing::screen
