// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace ray_tracing::screen::detail {
inline double dot(Vector a, Vector b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline Vector cross(Vector a, Vector b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
inline Vector scale(Vector a, double b) {
  return {a[0] * b, a[1] * b, a[2] * b};
}
inline Vector add(Vector a, Vector b) {
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline Vector project(Vector a, Vector n) {
  return add(a, scale(n, -dot(a, n)));
}
inline double length(Vector a) { return std::sqrt(dot(a, a)); }
inline void require(bool ok) {
  if (not ok) {
    throw std::invalid_argument("Invalid screen geometry, identity or input");
  }
}
inline Vector unit(Vector a) {
  const double l = length(a);
  if (not(l > 0 and std::isfinite(l))) {
    throw std::invalid_argument(
        "Invalid screen geometry, identity or input: expected "
        "positive finite vector length, got " +
        std::to_string(l));
  }
  return {a[0] / l, a[1] / l, a[2] / l};
}
inline double angle(Vector a, Vector b) {
  return std::atan2(length(cross(a, b)), dot(a, b));
}
inline Point delta(Point a, Point b) { return {a[0] - b[0], a[1] - b[1]}; }
inline double det(Point a, Point b) { return a[0] * b[1] - a[1] * b[0]; }
inline Vector combine(const Basis& columns, Point p) {
  return add(scale(columns[0], p[0]), scale(columns[1], p[1]));
}
inline Point components(const Basis& axes, Vector a) {
  return {dot(axes[0], a), dot(axes[1], a)};
}
}  // namespace ray_tracing::screen::detail
