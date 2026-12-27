// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
namespace {
using detail::require;
constexpr double pi = std::numbers::pi;
double wrap(double x, double length) {
  const double remainder = std::fmod(x, length);
  return remainder == 0. ? 0.
         : remainder < 0.
             ? std::min(std::nextafter(length, 0.), remainder + length)
             : remainder;
}
}  // namespace

Point fold_spherical(const C8& grid, Point p) {
  grid.size();
  require(grid.panorama and grid.width % 2 == 0 and std::isfinite(p[0]) and
          std::isfinite(p[1]));
  const double h = grid.height;
  double y = wrap(p[1], 2 * h);
  if (y == 0. or y == h)
    return {0., y};
  const bool reflected = y > h;
  return {wrap(wrap(p[0], grid.width) + (reflected ? .5 * grid.width : 0.),
               grid.width),
          reflected ? 2 * h - y : y};
}

SphericalPrediction predict_spherical(Vector center, Vector node, Basis axes,
                                      Vector sky, Basis columns) {
  using namespace detail;
  for (const auto& v : {center, node, axes[0], axes[1], sky})
    require(std::abs(length(v) - 1.) < 1.e-9);
  require(length(add(cross(axes[0], axes[1]), scale(center, -1.))) < 1.e-9);
  const double c = std::clamp(dot(center, node), -1., 1.);
  const Vector v = add(node, scale(center, -c));
  const double s = length(v);
  require(c > 0. or s > 1.e-14);
  const Vector delta = scale(v, s == 0. ? 1. : std::atan2(s, c) / s);
  const Vector change = combine(columns, components(axes, delta));
  return {unit(add(sky, change)), length(change)};
}

SphericalFilter::SphericalFilter(size_t width, size_t height)
    : SphericalFilter(width, height, true) {}
SphericalFilter::SphericalFilter(size_t width, size_t height,
                                 bool cache_positions)
    : grid_{width, height, true, 0.} {
  require(width % 2 == 0 and height >= 2 and width >= 4);
  const size_t count = grid_.size();
  if (not cache_positions) {
    return;
  }
  positions_.reserve(count);
  for (size_t q = 0; q < count; ++q) {
    positions_.push_back(grid_.position(q));
  }
}
Vector SphericalFilter::direction(Point p) const {
  const auto [x, y] = fold_spherical(grid_, p);
  if (y == 0. or y == grid_.height)
    return {0., 0., y == 0. ? 1. : -1.};
  const double longitude = 2 * pi * (x / grid_.width - .5);
  const double theta = pi * y / grid_.height;
  return {std::sin(theta) * std::sin(longitude),
          std::sin(theta) * std::cos(longitude), std::cos(theta)};
}
double SphericalFilter::area(size_t pixel) const {
  require(pixel < grid_.size() / 8);
  const double step = pi / grid_.height;
  return 4 * pi / grid_.width * std::sin(step * .5) *
         std::sin(step * (pixel / grid_.width + .5));
}
std::vector<SphericalOccurrence> SphericalFilter::occurrences(
    size_t pixel) const {
  require(pixel < grid_.size() / 8);
  std::vector<SphericalOccurrence> out;
  out.reserve(128);
  const double x = pixel % grid_.width + .5, y = pixel / grid_.width + .5;
  const double scale = 2 * pi * pi / (8. * grid_.width * grid_.height);
  for (int j = -2; j <= 2; ++j) {
    for (int i = -2; i <= 2; ++i) {
      const auto [a, b] = fold_spherical(grid_, {x + i, y + j});
      const size_t cell =
          static_cast<size_t>(b) * grid_.width + static_cast<size_t>(a);
      const bool reverse = y + j < 0. or y + j > grid_.height;
      for (size_t slot = 0; slot < 8; ++slot) {
        const size_t key = 8 * cell + slot;
        const auto [u, v] =
            positions_.empty() ? grid_.position(key) : positions_[key];
        const double kernel =
            gaussian_weight(i + (u - a), j + (reverse ? b - v : v - b));
        if (kernel > 0. and v > 0.) {
          out.push_back(
              {key, kernel * scale * std::sin(pi * v / grid_.height)});
        }
      }
    }
  }
  return out;
}
std::vector<double> SphericalFilter::average(size_t first, size_t count,
                                             std::span<const double> values,
                                             size_t channels) const {
  const size_t cells = grid_.size() / 8;
  require(first <= cells and count <= cells - first and channels > 0 and
          values.size() % channels == 0 and
          values.size() / channels == grid_.size());
  std::vector<double> out(count * channels);
  for (size_t j = 0; j < count; ++j) {
    double total = 0.;
    for (const auto [key, weight] : occurrences(first + j)) {
      total += weight;
      for (size_t k = 0; k < channels; ++k) {
        const double value = values[key * channels + k];
        require(std::isfinite(value));
        out[j * channels + k] += value * weight;
      }
    }
    require(total > 0. and std::isfinite(total));
    for (size_t k = 0; k < channels; ++k)
      out[j * channels + k] /= total;
  }
  return out;
}
}  // namespace ray_tracing::screen
