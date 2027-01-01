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

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
bool member(const Settings& s, int x, int y, const Primary& b,
            const Vector& d) {
  if (dot(b.sky.direction, d) <= 0)
    return false;
  const auto r = inverse(s, x, y, b, d);
  check(r.failure == Failure::none && std::isfinite(r.mu));
  return beam_weight(r.dx, r.dy) > 0;
}
struct Bounds {
  Vector center{}, width{};
};
// Inverse gnomonic normalization only shrinks transverse components.
// The longitudinal displacement is at most half the squared tangent radius.
Bounds bounds(const Settings& s, int x, int y, const Primary& b,
              const Rotation& field, bool cap, Statistics& stats) {
  const double dx = x + .5 - s.width * .5, dy = s.height * .5 - y - .5;
  const double length = std::sqrt(dx * dx + s.focal * s.focal + dy * dy);
  Vector u{}, v{};
  const auto& n = b.sky.direction;
  for (size_t k = 0; k < 3; ++k) {
    u[k] = (b.axes[0][0] * b.columns[0][k] + b.axes[1][0] * b.columns[1][k]) /
           length;
    v[k] = -(b.axes[0][2] * b.columns[0][k] + b.axes[1][2] * b.columns[1][k]) /
           length;
  }
  const double norm2 = dot(n, n);
  const double radius = 2 * std::sqrt(dot(u, u) + dot(v, v));
  // Use no pruning outside the reviewed small-field numerical regime.
  if (!(radius >= 1.e-10 && radius <= .25 && std::abs(norm2 - 1) <= 1.e-12)) {
    ++stats.full_scans;
    return {{}, {2, 2, 2}};
  }
  Bounds box;
  for (size_t i = 0; i < 3; ++i) {
    Vector axis{field[0][i], field[1][i], field[2][i]};
    box.center[i] = dot(axis, n);
    for (size_t j = 0; j < 3; ++j)
      axis[j] -= box.center[i] * n[j] / norm2;
    // Support function of the projected disk, plus radial sag and
    // outward rounding for the conditioned inverse and field rotation.
    box.width[i] =
        1.e-7 + (cap ? radius
                     : 2 * std::hypot(dot(axis, u), dot(axis, v)) +
                           .5 * radius * radius * std::abs(box.center[i]));
  }
  return box;
}
}  // namespace

bool Spatial::ellipse(const Rotation& field, const Settings& s, int x, int y,
                      const Primary& b, Scratch& scratch, Statistics& stats,
                      const std::function<bool(const Source&)>& emit,
                      bool cap_control) const {
  const auto start = Clock::now();
  const auto prior = stats.filter_seconds;
  validate(field);
  check(!scratch.active_ && emit && x >= 0 && x < s.width && y >= 0 &&
        y < s.height && s.focal > 1.e-8 && s.focal < 1.e12 &&
        inverse(s, x, y, b, b.sky.direction).failure == Failure::none);
  struct Reset {
    bool& active;
    ~Reset() { active = false; }
  } reset{scratch.active_};
  scratch.active_ = true;
  auto& hits = scratch.hits_;
  hits.clear();
  ++stats.queries;
  const auto box = bounds(s, x, y, b, field, cap_control, stats);
  auto examine = [&](const Source& row) {
    ++stats.examined;
    for (size_t i = 0; i < 3; ++i)
      if (std::abs(row.direction[i] - box.center[i]) > box.width[i])
        return;
    const auto tick = Clock::now();
    ++stats.candidates;
    Source star = row;
    for (size_t i = 0; i < 3; ++i)
      star.direction[i] = dot(field[i], row.direction);
    auto& d = star.direction;
    const double length = std::hypot(d[0], d[1], d[2]);
    for (auto& value : d)
      value /= length;
    if (!cap_control || box.width[0] == 2 ||
        std::hypot(d[0] - b.sky.direction[0], d[1] - b.sky.direction[1],
                   d[2] - b.sky.direction[2]) <= box.width[0]) {
      ++stats.tests;
      if (member(s, x, y, b, d)) {
        if (hits.size() == scratch.limit_)
          throw std::length_error("EllipticalBeam hit capacity");
        hits.push_back(star);
        stats.high_water = std::max(stats.high_water, hits.size());
      }
    }
    stats.filter_seconds += elapsed(tick);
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
    examine(range[mid]);
    const double split = range[mid].direction[axis];
    if (box.center[axis] - box.width[axis] <= split)
      self(self, range.first(mid), (axis + 1) % 3);
    if (box.center[axis] + box.width[axis] >= split)
      self(self, range.subspan(mid + 1), (axis + 1) % 3);
  };
  search(search, data_, 0);
  std::sort(hits.begin(), hits.end(),
            [](const Source& a, const Source& b) { return a.id < b.id; });
  stats.traversal_seconds += elapsed(start) - (stats.filter_seconds - prior);
  for (const auto& star : hits) {
    ++stats.delivered;
    if (!emit(star))
      return false;
  }
  return true;
}

Frame render_elliptical(const Spatial& sky, const Settings& s,
                        const HybridBeam& receiver, size_t capacity,
                        const Rotation& field, bool cap_control) {
  const auto t = s.tile;
  check(receiver.primary && !s.hybrid && !s.split_exterior && !s.discover &&
        capacity <= s.max_candidates && s.focal > 1.e-8 && s.focal < 1.e12 &&
        t.left >= 0 && t.top >= 0 && t.right <= s.width &&
        t.bottom <= s.height && t.right > t.left && t.bottom > t.top &&
        size_t(t.right - t.left) <= s.max_pixels / (t.bottom - t.top));
  validate(field);
  Scratch scratch(capacity);
  Frame frame{};
  auto& out = frame.light;
  out.elliptical = true;
  out.pixels.resize(size_t(t.right - t.left) * (t.bottom - t.top));
  out.mask.resize(out.pixels.size());
  size_t k = 0;
  for (int y = t.top; y < t.bottom; ++y)
    for (int x = t.left; x < t.right; ++x, ++k) {
      const Id pixel = Id(y) * s.width + x;
      const auto b = receiver.primary(pixel);
      const auto failure = inverse(s, x, y, b, b.sky.direction).failure;
      if (failure != Failure::none) {
        ++out.beam_counts[static_cast<size_t>(failure)];
        out.incomplete = true;
        out.mask[k] = failure == Failure::captured    ? capture
                      : failure == Failure::absent    ? missing
                      : failure == Failure::condition ? singular
                                                      : numerical;
        continue;
      }
      check(sky.ellipse(
          field, s, x, y, b, scratch, frame.statistics,
          [&](const Source& star) {
            const auto start = Clock::now();
            if (out.beam_counts[0] >= pair_limit)
              throw std::length_error("EllipticalBeam pair limit");
            ++out.beam_counts[0];
            const auto r = inverse(s, x, y, b, star.direction);
            const double weight = beam_weight(r.dx, r.dy);
            for (size_t i = 0; i < 3; ++i) {
              const double value = star.xyz[i] * (r.mu * weight);
              out.pixels[k][i] += value;
              out.retained[i] += value;
              if (!std::isfinite(out.retained[i]))
                throw std::overflow_error("EllipticalBeam flux overflow");
            }
            if (receiver.observe)
              receiver.observe(
                  {pixel, star.id, 0, r, weight, 0, star.xyz, false});
            frame.statistics.deposit_seconds += elapsed(start);
            return true;
          },
          cap_control));
    }
  return frame;
}
}  // namespace stellar
