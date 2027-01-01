// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "SyntheticSky.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace stellar {
namespace {
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid spatial query, row or capacity");
}
double dot(const Vector& a, const Vector& b) {
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}
void validate(const Rotation& r) {
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j <= i; ++j)
      check(std::abs(dot(r[i], r[j]) - (i == j)) <= 1.e-13);
  check(r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) +
            r[0][1] * (r[1][2] * r[2][0] - r[1][0] * r[2][2]) +
            r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]) >
        0.);
}
constexpr size_t leaf = 16;
void partition_rows(std::span<Source> range, size_t axis, size_t& count) {
  if (range.size() <= leaf)
    return;
  const auto mid = range.size() / 2;
  ++count;
  std::nth_element(range.begin(), range.begin() + mid, range.end(),
                   [axis](const auto& a, const auto& b) {
                     return a.direction[axis] == b.direction[axis]
                                ? a.id < b.id
                                : a.direction[axis] < b.direction[axis];
                   });
  partition_rows(range.first(mid), (axis + 1) % 3, count);
  partition_rows(range.subspan(mid + 1), (axis + 1) % 3, count);
}
}  // namespace
Scratch::Scratch(size_t capacity) : limit_(capacity) {
  check(capacity <= 100000);
  hits_.reserve(capacity);
}
Spatial::Spatial(std::vector<Source>&& data, Startup stats, bool prepared)
    : data_(std::move(data)), startup_(stats) {
  const auto start = std::chrono::steady_clock::now();
  check(data_.capacity() <= rows);
  for (const auto& s : data_)
    check(std::abs(dot(s.direction, s.direction) - 1.) < 1.e-13);
  if (!prepared) {
    partition_rows(data_, 0, startup_.partitions);
    ++startup_.builds;
  }
  startup_.resident_bytes = data_.capacity() * sizeof(Source);
  startup_.build_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
}
Spatial::Handle Spatial::fixture(std::span<const Source> input) {
  check(input.size() <= 100000);
  Id last = 0;
  for (const auto& s : input) {
    check(s.id > last && (s.id >> 63) == 1);
    for (double v : s.xyz)
      check(v >= 0 && std::isfinite(v));
    last = s.id;
  }
  return Handle(
      new Spatial(std::vector<Source>(input.begin(), input.end()), {}));
}
bool Spatial::visit(const Rotation& field, const Vector& center, double radius,
                    Scratch& scratch, Statistics& stats,
                    const std::function<bool(const Source&)>& emit) const {
  check(!scratch.active_ && emit && radius >= 0 && radius <= 2. + 2.e-12 &&
        std::abs(dot(center, center) - 1.) <= 1.e-13);
  validate(field);
  struct Reset {
    bool& active;
    ~Reset() { active = false; }
  } reset{scratch.active_};
  scratch.active_ = true;
  auto& hits = scratch.hits_;
  hits.clear();
  ++stats.queries;
  const double bound = radius + 1.e-12;
  // Orthogonal inverse of the field box. Each column has L1 <= sqrt(3).
  // Slack covers the checked orthogonality and unit-length errors, as
  // well as rounding in the forward normalization and inverse projection.
  const double width = 1.733 * bound + 2.e-12;
  Vector p{};
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      p[i] += field[j][i] * center[j];
  auto examine = [&](const Source& row) {
    ++stats.examined;
    for (size_t i = 0; i < 3; ++i)
      if (std::abs(row.direction[i] - p[i]) > width)
        return;
    Source candidate = row;
    auto& v = candidate.direction;
    v = {};
    for (size_t i = 0; i < 3; ++i)
      for (size_t k = 0; k < 3; ++k)
        v[i] += field[i][k] * row.direction[k];
    const double n = std::hypot(v[0], v[1], v[2]);
    for (size_t i = 0; i < 3; ++i) {
      v[i] /= n;
      if (std::abs(v[i] - center[i]) > bound)
        return;
    }
    if (hits.size() == scratch.limit_)
      throw std::length_error("Spatial candidate capacity exhausted");
    hits.push_back(candidate);
    ++stats.candidates;
    stats.high_water = std::max(stats.high_water, hits.size());
  };
  auto search = [&](auto&& self, std::span<const Source> range,
                    size_t axis) -> void {
    ++stats.visits;
    if (range.size() <= leaf) {
      for (const auto& row : range)
        examine(row);
      return;
    }
    const auto mid = range.size() / 2;
    const auto& row = range[mid];
    examine(row);
    const double split = row.direction[axis];
    if (p[axis] - width - 1.e-13 <= split)
      self(self, range.first(mid), (axis + 1) % 3);
    if (p[axis] + width + 1.e-13 >= split)
      self(self, range.subspan(mid + 1), (axis + 1) % 3);
  };
  search(search, data_, 0);
  std::sort(hits.begin(), hits.end(),
            [](const auto& a, const auto& b) { return a.id < b.id; });
  for (const auto& s : hits) {
    ++stats.delivered;
    if (!emit(s))
      return false;
  }
  return true;
}
Frame render_synthetic(const Spatial& sky, const Settings& settings,
                       const std::vector<Site>& sites,
                       const std::vector<Cell>& cells, size_t capacity,
                       const std::function<void(const Image&)>& observe,
                       const Rotation& field) {
  check(capacity <= settings.max_candidates);
  validate(field);
  Scratch work(capacity);
  Statistics stats{};
  auto light = render(
      settings, sites, cells,
      [&](const Vector& p, double r, const Sink& sink) {
        return sky.visit(field, p, r, work, stats, [&](const Source& s) {
          sink(s);
          return true;
        });
      },
      observe);
  return {std::move(light), stats};
}
}  // namespace stellar
