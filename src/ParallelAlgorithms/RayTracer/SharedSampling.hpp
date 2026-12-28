// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdint>

#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace ray_tracing::screen {
/// Eight scrambled Sobol points per cell, seed 7562000, replicate zero.
/// Legacy grids admit up to 2^24 cells. Extended grids admit up to
/// 2^26 cells with axes <= 2^21 for exact 32-bit fractions in double.
/// The first 2^24 cells always use the original counters. Within a grid,
/// key = 8 * (y * width + x) + slot. Changing the width changes this map.
/// All grids reuse the same digital shifts for a given linear cell index.
struct C8 {
  /// Output columns.
  size_t width;
  /// Output rows.
  size_t height;
  /// Wrap longitude on an equirectangular grid.
  bool panorama;
  /// Perspective focal length in image widths.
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
  /// Global C8 key, unchanged under camera rotation.
  uint64_t key;
  /// Row-major camera pixel index.
  size_t parent;
  /// Right and down displacements in camera pixels.
  Point offset;
  /// Select the polar camera for this launch.
  bool rolled;
};

/// Calibrated camera-frame transforms for 4096 by 3072 perspective
/// (120 degrees horizontally) and 4096 by 2048 full panorama only.
/// Keys identify the actual ordinary sessions, including camera orientation.
struct LaunchEncoder {
  /// Output lattice and projection.
  C8 grid;
  /// Ordinary ray key for the main camera.
  std::string primary;
  /// Ray key for the rotated panorama camera.
  std::string polar;
  /// Encode ordinary launches in input key order.
  std::vector<Launch> encode(const std::vector<uint64_t>& keys,
                             int threads = 1) const;
  /// Borrow the polar session key if rolled, otherwise the primary key.
  const std::string& identity(bool rolled) const;
};
}  // namespace ray_tracing::screen
