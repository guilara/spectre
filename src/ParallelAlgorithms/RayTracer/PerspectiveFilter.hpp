// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"

namespace ray_tracing::screen {
/// Clip the Gaussian to the detector or continue its focal plane by two cells.
enum class PerspectiveBoundary { Clip, Margin };

/// One positive occurrence, in the PerspectiveC8-v1 key space.
struct PerspectiveTap {
  size_t key;
  double weight;
};

/// Serial, square-pixel perspective layout. No camera state or ray evolution.
/// Bind keys to the event, raster and horizontal opening. Include the boundary
/// policy for filtered products. Do not mix these keys with panorama records.
class PerspectiveFilter {
 public:
  /// Horizontal opening in degrees. The visible raster fixes both scales.
  PerspectiveFilter(size_t width, size_t height, double horizontal_degrees,
                    PerspectiveBoundary boundary);
  /// Pair of opening angles for a centered Camera of the visible resolution.
  PerspectiveProjection projection() const;
  /// Addressable center count including any exterior rectangle.
  size_t cells() const;
  size_t eligible() const;
  Vector sample_direction(size_t key) const;
  bool margin() const { return boundary_ == PerspectiveBoundary::Margin; }
  /// Cell index for signed column and row, visible cells numbered first.
  size_t cell(int64_t x, int64_t y) const;
  /// Camera indices of the center, including exterior centers.
  Point center(size_t id) const;
  /// Camera indices of C8 key 8 * cell + slot, relative to pixel centers.
  Point sample(size_t key) const;
  /// Evaluate a centered Camera at a continuous index on this plane.
  ScreenDirection direction(const Camera& camera, Point index) const;
  /// Angular area in steradians of a visible output pixel.
  double area(size_t pixel) const;
  /// Raw Gaussian times differential angular measure divided by eight.
  std::vector<PerspectiveTap> occurrences(size_t pixel) const;
  /// Filter a complete key-indexed terminal table, including explicit misses.
  diffuse::Pixel filter(size_t pixel,
                        std::span<const diffuse::Terminal> terminals,
                        SkyFunction sky = diffuse_skies) const;

 private:
  size_t width_, height_;
  double horizontal_, vertical_, focal_;
  PerspectiveBoundary boundary_;
};
}  // namespace ray_tracing::screen
