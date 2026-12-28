// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace ray_tracing::screen {
namespace {
constexpr double half_degree = std::numbers::pi / 360.;
// A virtual square for extracting just the two digital shifts by linear ID.
// Each integer coordinate has room for all 32 fractional bits.
constexpr size_t side = 1UL << 13;
constexpr C8 stream{side, side, false, 1.};
}  // namespace
PerspectiveFilter::PerspectiveFilter(size_t width, size_t height, double angle,
                                     PerspectiveBoundary boundary)
    : width_(width), height_(height), horizontal_(angle), boundary_(boundary) {
  constexpr size_t limit = (1UL << 21) - 2;
  if (width == 0 or height == 0 or width > limit or height > limit or
      (boundary != PerspectiveBoundary::Clip and
       boundary != PerspectiveBoundary::Margin) or
      cells() > stream.size() / 8)
    throw std::invalid_argument(
        "Invalid perspective raster or C8 halo overflow");
  if (not(angle > 0. and angle < 180.))
    throw std::invalid_argument(
        "Perspective opening must be in (0,180) degrees");
  focal_ = .5 * width / std::tan(angle * half_degree);
  vertical_ = std::atan(.5 * height / focal_) / half_degree;
  // Reject poorly resolved reciprocal angles, including near-pole exterior
  // launches. Camera converts the two angles back to slopes independently.
  const double ratio =
      2. * focal_ * std::tan(vertical_ * std::numbers::pi / 360.) / height;
  const double check =
      2. * focal_ * std::tan(angle * std::numbers::pi / 360.) / width;
  if (not(std::isfinite(focal_) and focal_ > 1.e-3 and focal_ < 1.e15 and
          vertical_ > 0. and vertical_ < 180. and
          std::abs(ratio - 1.) < 1.e-12 and std::abs(check - 1.) < 1.e-12))
    throw std::invalid_argument(
        "Unresolvable perspective focal length or aspect ratio");
}
PerspectiveProjection PerspectiveFilter::projection() const {
  return PerspectiveProjection{{horizontal_, vertical_}};
}
size_t PerspectiveFilter::cells() const {
  return boundary_ == PerspectiveBoundary::Clip ? width_ * height_
                                                : (width_ + 4) * (height_ + 4);
}
size_t PerspectiveFilter::eligible() const {
  size_t count = 8 * width_ * height_;
  for (size_t q = count; q < 8 * cells(); ++q) {
    const auto [x, y] = sample(q);
    const auto dx = x - std::clamp(std::round(x), 0., double(width_ - 1));
    const auto dy = y - std::clamp(std::round(y), 0., double(height_ - 1));
    count += gaussian_weight(dx, dy) > 0.;
  }
  return count;
}
Vector PerspectiveFilter::sample_direction(size_t key) const {
  return screen_direction(projection(), {width_, height_}, true, sample(key),
                          {0., 1., 0.}, {1., 0., 0.}, {0., 0., 1.})
      .direction;
}
size_t PerspectiveFilter::cell(int64_t x, int64_t y) const {
  const auto w = static_cast<int64_t>(width_),
             h = static_cast<int64_t>(height_);
  if (x >= 0 and x < w and y >= 0 and y < h)
    return static_cast<size_t>(y * w + x);
  if (boundary_ != PerspectiveBoundary::Margin or x < -2 or x >= w + 2 or
      y < -2 or y >= h + 2)
    throw std::out_of_range("Outside perspective donor rectangle");
  const auto first = w * h;
  if (y < 0 or y >= h)
    return static_cast<size_t>(first + (y < 0 ? y + 2 : y - h + 2) * (w + 4) +
                               x + 2);
  return static_cast<size_t>(first + 4 * (w + 4) + 4 * y +
                             (x < 0 ? x + 2 : x - w + 2));
}
Point PerspectiveFilter::center(size_t id) const {
  if (id >= cells())
    throw std::out_of_range("Invalid perspective center");
  if (id < width_ * height_)
    return {double(id % width_), double(id / width_)};
  id -= width_ * height_;
  if (id < 4 * (width_ + 4)) {
    const size_t row = id / (width_ + 4);
    return {double(id % (width_ + 4)) - 2.,
            double(row) - 2. + (row < 2 ? 0. : double(height_))};
  }
  id -= 4 * (width_ + 4);
  return {double(id % 4) - 2. + (id % 4 < 2 ? 0. : double(width_)),
          double(id / 4)};
}
Point PerspectiveFilter::sample(size_t key) const {
  const auto p = center(key / 8);
  const auto u = stream.position(key);
  return {p[0] + (u[0] - std::floor(u[0]) - .5),
          p[1] + (u[1] - std::floor(u[1]) - .5)};
}
ScreenDirection PerspectiveFilter::direction(const Camera& camera,
                                             Point index) const {
  const auto* p = std::get_if<PerspectiveProjection>(&camera.projection());
  if (p == nullptr or *p != projection() or not camera.center_rays() or
      camera.only_upper_half() or
      camera.resolution() != std::array<size_t, 2>{width_, height_})
    throw std::invalid_argument("Mismatched perspective camera");
  const double halo = boundary_ == PerspectiveBoundary::Margin ? 2. : 0.;
  if (not(index[0] >= -.5 - halo and index[0] <= width_ - .5 + halo and
          index[1] >= -.5 - halo and index[1] <= height_ - .5 + halo))
    throw std::out_of_range("Outside perspective plane");
  return camera.screen_direction(index);
}
double PerspectiveFilter::area(size_t pixel) const {
  if (pixel >= width_ * height_)
    throw std::out_of_range("Invalid perspective target");
  // Two oriented triangles of unnormalized rays (x,y,f). Both scalar
  // triple products are f exactly. Avoid subtracting four close atan values.
  const long double x = static_cast<long double>(pixel % width_) - .5L * width_;
  const long double y =
      static_cast<long double>(pixel / width_) - .5L * height_;
  const long double f = focal_, r = x * x + y * y + f * f;
  const long double a = std::sqrt(r), b = std::sqrt(r + 2 * x + 1),
                    c = std::sqrt(r + 2 * (x + y + 1)),
                    d = std::sqrt(r + 2 * y + 1);
  const long double ac = r + x + y;
  return static_cast<double>(
      2 * (std::atan2(f, a * b * c + (r + x) * c + (ac + x + 1) * a + ac * b) +
           std::atan2(f, a * c * d + ac * d + (ac + y + 1) * a + (r + y) * c)));
}
std::vector<PerspectiveTap> PerspectiveFilter::occurrences(size_t pixel) const {
  if (pixel >= width_ * height_)
    throw std::out_of_range("Invalid perspective target");
  const auto x = static_cast<int64_t>(pixel % width_),
             y = static_cast<int64_t>(pixel / width_);
  std::vector<PerspectiveTap> row;
  row.reserve(128);
  for (auto j = y - 2; j <= y + 2; ++j) {
    for (auto i = x - 2; i <= x + 2; ++i) {
      if (boundary_ == PerspectiveBoundary::Clip and
          (i < 0 or j < 0 or i >= static_cast<int64_t>(width_) or
           j >= static_cast<int64_t>(height_)))
        continue;
      const size_t first = 8 * cell(i, j);
      for (size_t key = first; key < first + 8; ++key) {
        const auto pos = sample(key);
        const double g = gaussian_weight(pos[0] - x, pos[1] - y);
        if (g == 0.)
          continue;
        const double u = pos[0] + .5 - .5 * width_,
                     v = pos[1] + .5 - .5 * height_;
        const double r = std::sqrt(u * u + v * v + focal_ * focal_);
        row.push_back({key, g * focal_ / (8. * r * r * r)});
      }
    }
  }
  return row;
}
diffuse::Pixel PerspectiveFilter::filter(
    size_t pixel, std::span<const diffuse::Terminal> terminals,
    SkyFunction sky) const {
  if (terminals.size() != 8 * cells() or sky == nullptr)
    throw std::invalid_argument("Incomplete perspective table or missing sky");
  std::vector<diffuse::Contribution> row;
  row.reserve(128);
  for (auto [key, weight] : occurrences(pixel)) {
    const auto& t = terminals[key];
    if (t.stop < PhotonStop::Source or t.stop > PhotonStop::SupportEnd or
        ((t.stop == PhotonStop::Source) !=
         (t.assessment == SourceAssessment::Crossing)))
      throw std::invalid_argument(
          "Missing or inconsistent perspective terminal");
    auto& entry = row.emplace_back(diffuse::Contribution{weight, std::nullopt});
    switch (t.assessment) {
      case SourceAssessment::Crossing:
        if (not(std::abs(std::hypot(t.sky[0], t.sky[1], t.sky[2]) - 1.) <
                1.e-9))
          throw std::invalid_argument("Invalid perspective crossing");
        entry.light = sky(t.sky);
        break;
      case SourceAssessment::ModelAbsent:
        entry.light = Colors{};
        break;
      case SourceAssessment::NumericalMiss:
      case SourceAssessment::Incomplete:
        break;
      default:
        throw std::invalid_argument("Invalid perspective assessment");
    }
  }
  return diffuse::filter_pixel(area(pixel), row);
}
}  // namespace ray_tracing::screen
