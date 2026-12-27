// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace ray_tracing::screen {
/// Canonical edge coordinates. Longitude at either pole is defined as zero
/// in edge coordinates. Only even-width full panoramas are supported.
Point fold_spherical(const C8& grid, Point position);

/// The displacement is the logarithm on the viewing sphere in the two
/// orthonormal launch axes. Columns are source derivatives per radian.
struct SphericalPrediction {
  Vector sky;
  double excursion;
};
SphericalPrediction predict_spherical(Vector center, Vector node, Basis axes,
                                      Vector sky, Basis columns);

/// One physical C8 key can have multiple extended-chart occurrences.
/// Weight includes the chart Jacobian and 1/8, before normalization.
struct SphericalOccurrence {
  size_t key;
  double weight;
};

/// Uncalibrated full-sphere quadrature. Keep the same layout for every sky.
/// Pixel and node keys are global within the frame. The caller must retain
/// the scene key alongside any exported arrays.
class SphericalFilter {
 public:
  SphericalFilter(size_t width, size_t height);
  /// Scalar layout without a resident position table for local stencils.
  SphericalFilter(size_t width, size_t height, bool cache_positions);
  const std::vector<Point>& positions() const { return positions_; }
  Vector direction(Point position) const;
  double area(size_t pixel) const;
  std::vector<SphericalOccurrence> occurrences(size_t pixel) const;
  /// Average contiguous node-major channels over a row-major pixel range.
  /// Include indicator channels for unresolved nodes and pass zero for
  /// their light. No mask-dependent renormalization.
  std::vector<double> average(size_t first, size_t count,
                              std::span<const double> values,
                              size_t channels) const;

 private:
  C8 grid_;
  std::vector<Point> positions_;
};
}  // namespace ray_tracing::screen
