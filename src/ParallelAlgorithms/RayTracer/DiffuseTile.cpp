// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <unordered_map>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen::diffuse {
namespace {
using detail::require;
size_t product(size_t a, size_t b) {
  require(b == 0 or a <= std::numeric_limits<size_t>::max() / b);
  return a * b;
}
size_t stride(Pass pass) {
  switch (pass) {
    case Pass::Edges:
    case Pass::Centers:
      return sizeof(Center);
    case Pass::Samples:
      return sizeof(Prediction);
    case Pass::Classes:
      return sizeof(SourceAssessment);
    case Pass::Reverse:
      return sizeof(Mixture);
    case Pass::Direct:
      return sizeof(Reply<Terminal>);
    default:
      throw std::invalid_argument("Unknown diffuse pass");
  }
}
C8 grid(const Partition& l) {
  C8 g{l.width(), l.height(), true, 0.};
  require(g.width >= 4 and g.width % 2 == 0 and g.height >= 2);
  g.size();
  return g;
}
}  // namespace
Partition::Partition(size_t w, size_t h, size_t side)
    : width_(w), height_(h), side_(side) {
  require(w and h and side);
  product(w, h);
  columns_ = 1 + (w - 1) / side;
  count_ = product(columns_, 1 + (h - 1) / side);
}
Partition::Partition(size_t w, size_t h, size_t side, double angle, bool margin)
    : Partition(w, h, side) {
  if (angle != 0.)
    plane_.emplace(
        w, h, angle,
        margin ? PerspectiveBoundary::Margin : PerspectiveBoundary::Clip);
  else
    require(!margin);
}
std::vector<size_t> Partition::owned(size_t id) const {
  auto result = pixels(id);
  if (!plane_ || !plane_->margin())
    return result;
  const auto r = rectangle(id);
  for (int64_t y = int64_t(r.y) - 2; y < int64_t(r.y + r.height) + 2; ++y)
    for (int64_t x = int64_t(r.x) - 2; x < int64_t(r.x + r.width) + 2; ++x) {
      const auto p = plane_->cell(x, y);
      if (p >= width_ * height_ && owner(p) == id)
        result.push_back(p);
    }
  std::sort(result.begin(), result.end());
  return result;
}
Tile Partition::rectangle(size_t id) const {
  require(id < count_);
  const size_t x = (id % columns_) * side_, y = (id / columns_) * side_;
  return {x, y, std::min(side_, width_ - x), std::min(side_, height_ - y)};
}
size_t Partition::owner(size_t p) const {
  require(p < cells());
  if (p >= width_ * height_) {
    const auto [x, y] = plane_->center(p);
    p = size_t(std::clamp(y, 0., double(height_ - 1))) * width_ +
        size_t(std::clamp(x, 0., double(width_ - 1)));
  }
  return p / width_ / side_ * columns_ + p % width_ / side_;
}
size_t Partition::sample_owner(size_t key) const {
  require(key < product(cells(), 8));
  return owner(key / 8);
}
std::vector<size_t> Partition::pixels(size_t id, size_t halo) const {
  const auto r = rectangle(id);
  require(halo <= 2);
  if (halo != 0 && !plane_) {
    grid(*this);
  }
  std::vector<size_t> result;
  result.reserve(product(r.width + 2 * halo, r.height + 2 * halo));
  for (size_t j = 0; j < r.height + 2 * halo; ++j) {
    for (size_t i = 0; i < r.width + 2 * halo; ++i) {
      if (halo == 0) {
        result.push_back((r.y + j) * width_ + r.x + i);
      } else if (plane_) {
        const auto x = r.x + i - halo, y = r.y + j - halo;
        if (x < width_ && y < height_)
          result.push_back(y * width_ + x);
      } else {
        const auto [x, y] =
            fold_spherical({width_, height_, true, 0.},
                           {r.x + i + .5 - halo, r.y + j + .5 - halo});
        result.push_back(static_cast<size_t>(y) * width_ +
                         static_cast<size_t>(x));
      }
    }
  }
  if (halo) {
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
  }
  return result;
}
size_t Partition::admission(size_t id, size_t limit) const {
  grid(*this);
  const auto r = rectangle(id);
  // Two nested radius-two supports, including the remote mixture pass.
  const size_t padded = product(r.width + 8, r.height + 8);
  const size_t bytes = product(padded, 32768);
  require(bytes <= limit);
  return bytes;
}
Receipts::Receipts(const Partition& l, Route route,
                   std::span<const size_t> keys, size_t chunk_size)
    : count_(keys.size()) {
  require(route.destination < l.count() and chunk_size > 0 and
          std::is_sorted(keys.begin(), keys.end()) and
          std::adjacent_find(keys.begin(), keys.end()) == keys.end());
  stride(route.pass);
  std::map<size_t, size_t> active;
  for (size_t i = 0; i < keys.size(); ++i) {
    const auto p = route.pass == Pass::Samples or route.pass == Pass::Direct
                       ? l.sample_owner(keys[i])
                       : l.owner(keys[i]);
    if (not active.contains(p) or
        requests_[active.at(p)].keys.size() == chunk_size) {
      active[p] = requests_.size();
      route.source = p;
      route.chunk = requests_.size();
      requests_.push_back({route, {}});
      indices_.emplace_back();
    }
    const auto j = active.at(p);
    requests_[j].keys.push_back(keys[i]);
    indices_[j].push_back(i);
  }
  if (keys.empty()) {
    route.source = route.destination;
    route.chunk = 0;
    requests_.push_back({route, {}});
    indices_.emplace_back();
  }
  missing_ = requests_.size();
  received_.resize(missing_);
}
Route Receipts::first_missing() const {
  require(not ready());
  return requests_[static_cast<size_t>(
                       std::find(received_.begin(), received_.end(), false) -
                       received_.begin())]
      .route;
}
Packet Receipts::pack(const Chunk& request, std::span<const std::byte> values) {
  const auto n = product(request.keys.size(), stride(request.route.pass));
  require(values.size() == n);
  const auto ids = std::as_bytes(std::span(request.keys));
  require(n <= std::numeric_limits<size_t>::max() - ids.size());
  Packet p{request.route, std::vector<std::byte>(ids.size() + n)};
  if (n) {
    std::memcpy(p.bytes.data(), ids.data(), ids.size());
    std::memcpy(p.bytes.data() + ids.size(), values.data(), n);
  }
  return p;
}
void Receipts::accept(const Packet& packet, std::span<std::byte> output) {
  const auto j = packet.route.chunk;
  require(j < requests_.size() and packet.route == requests_[j].route and
          not received_[j]);
  const auto& keys = requests_[j].keys;
  const auto step = stride(packet.route.pass);
  require(output.size() == product(count_, step) and
          packet.bytes.size() == product(keys.size(), step + sizeof(size_t)));
  const auto ids = std::as_bytes(std::span(keys));
  require(ids.empty() or
          std::memcmp(packet.bytes.data(), ids.data(), ids.size()) == 0);
  for (size_t i = 0; i < keys.size(); ++i) {
    std::memcpy(output.data() + indices_[j][i] * step,
                packet.bytes.data() + ids.size() + i * step, step);
  }
  received_[j] = true;
  --missing_;
}
Stencil::Stencil(const Partition& l, std::span<const size_t> pixels)
    : plane_(l.plane()), pixels_(pixels.begin(), pixels.end()) {
  require(std::is_sorted(pixels.begin(), pixels.end()) and
          std::adjacent_find(pixels.begin(), pixels.end()) == pixels.end());
  if (!plane_)
    geometry_.emplace(l.width(), l.height(), false);
  entries_.reserve(product(pixels.size(), 112));
  offsets_.reserve(pixels.size() + 1);
  std::unordered_map<size_t, size_t> index;
  index.reserve(pixels.size() * 2);
  offsets_.push_back(0);
  // Index each physical cell once. Use the mask to avoid requesting unused
  // slots.
  for (size_t p : pixels) {
    std::vector<SphericalOccurrence> row;
    if (plane_) {
      for (auto [q, w] : plane_->occurrences(p))
        row.push_back({q, w});
    } else
      row = geometry_->occurrences(p);
    for (auto& e : row) {
      index[e.key / 8] |= size_t{1} << (e.key % 8);
    }
    entries_.insert(entries_.end(), row.begin(), row.end());
    offsets_.push_back(entries_.size());
  }
  std::vector<size_t> cells;
  cells.reserve(index.size());
  for (const auto& pair : index) {
    cells.push_back(pair.first);
  }
  std::sort(cells.begin(), cells.end());
  keys_.reserve(cells.size() * 8);
  for (size_t p : cells) {
    auto& mask = index.at(p);
    const size_t base = keys_.size();
    for (size_t s = 0; s < 8; ++s) {
      if (mask & (size_t{1} << s)) {
        keys_.push_back(8 * p + s);
      }
    }
    mask |= base << 8;
  }
  size_t last = l.cells(), info = 0;
  for (auto& e : entries_) {
    if (last != e.key / 8) {
      last = e.key / 8;
      info = index.at(last);
    }
    const auto below = (size_t{1} << (e.key % 8)) - 1;
    e.key = (info >> 8) + static_cast<size_t>(std::popcount(info & below));
  }
}
size_t Stencil::storage() const {
  return sizeof(size_t) *
             (keys_.capacity() + pixels_.capacity() + offsets_.capacity()) +
         sizeof(SphericalOccurrence) * entries_.capacity();
}
std::span<const SphericalOccurrence> Stencil::taps(size_t row) const {
  require(row < pixels_.size());
  return std::span(entries_).subspan(offsets_[row],
                                     offsets_[row + 1] - offsets_[row]);
}
Mixture Stencil::mixture(size_t row,
                         std::span<const SourceAssessment> classes) const {
  require(classes.size() == keys_.size());
  const auto entries = taps(row);
  const double d = footprint_denominator(entries);
  std::array<double, 4> f{};
  for (auto [i, u] : entries) {
    const size_t h = static_cast<size_t>(classes[i]);
    require(h < 4);
    f[h] += u / d;
  }
  double m = 0.;
  for (size_t h = 0; h < 4; ++h) {
    for (size_t k = 0; k < h; ++k) {
      m += 2. * f[h] * f[k];
    }
  }
  return {d, m};
}
Pixel Stencil::filter(size_t row,
                      std::span<const std::optional<Colors>> light) const {
  require(light.size() == keys_.size());
  std::array<Contribution, 200> buffer;
  const auto entries = taps(row);
  require(entries.size() <= buffer.size());
  size_t n = 0;
  for (auto [i, u] : entries) {
    buffer[n++] = {u, light[i]};
  }
  return filter_pixel(
      plane_ ? plane_->area(pixels_[row]) : geometry_->area(pixels_[row]),
      std::span(buffer).first(n));
}
std::array<size_t, 4> neighbors(const Partition& l, size_t p) {
  if (l.plane()) {
    const auto [x, y] = l.plane()->center(p);
    const int64_t h = l.plane()->margin() ? 2 : 0;
    auto neighbor = [&](int64_t i, int64_t j) {
      return i < -h || j < -h || i >= int64_t(l.width()) + h ||
                     j >= int64_t(l.height()) + h
                 ? p
                 : l.plane()->cell(i, j);
    };
    return {neighbor(x - 1, y), neighbor(x + 1, y), neighbor(x, y - 1),
            neighbor(x, y + 1)};
  }
  const auto g = grid(l);
  const auto w = g.width;
  require(p < l.cells());
  const auto x = p % w, base = p - x, pole = base + (x + w / 2) % w;
  return {base + (x + w - 1) % w, base + (x + 1) % w, p < w ? pole : p - w,
          p >= l.cells() - w ? pole : p + w};
}
Score donor_score(const Center& c, const std::array<Center, 4>& edges) {
  Score score{};
  if (c.reason == DerivativeReason::Valid) {
    require(c.result.assessment == SourceAssessment::Crossing);
    score.sigma = stretch(c.columns);
  }
  for (const auto& other : edges) {
    score.boundary |= c.result.assessment != other.result.assessment;
    if (score.sigma and other.reason == DerivativeReason::Valid) {
      const auto y = predict_spherical(c.launch, other.launch, c.axes,
                                       c.result.sky, c.columns);
      const double r = detail::angle(y.sky, other.result.sky);
      score.severity = std::max(score.severity.value_or(0.), r / .001);
    }
  }
  return score;
}
Prediction reconstruct(const Partition& l, size_t q, const Center& c) {
  require(q / 8 < l.cells());
  Prediction x{};
  x.assessment = c.result.assessment;
  x.sky.fill(std::numeric_limits<double>::quiet_NaN());
  if (c.reason == DerivativeReason::Valid) {
    require(x.assessment == SourceAssessment::Crossing);
    const auto y = predict_spherical(
        c.launch,
        l.plane() ? l.plane()->sample_direction(q)
                  : SphericalFilter(l.width(), l.height(), false)
                        .direction(grid(l).position(q)),
        c.axes, c.result.sky, c.columns);
    x.sky = y.sky;
    x.excursion = y.excursion;
  }
  return x;
}
void transpose_row(const Partition& l, size_t owner, size_t p,
                   std::span<const SphericalOccurrence> taps,
                   std::span<const size_t> keys, Mixture mix,
                   std::span<Score> scores, bool boundary_only,
                   std::span<const size_t> owned) {
  const auto r = l.rectangle(owner);
  require(scores.size() ==
              8 * (l.plane() ? owned.size() : r.width * r.height) and
          mix.denominator > 0. and std::isfinite(mix.denominator) and
          mix.mixed >= 0. and mix.mixed <= 1.);
  const double omega =
      l.plane() ? l.plane()->area(p)
                : SphericalFilter(l.width(), l.height(), false).area(p);
  for (const auto [j, u] : taps) {
    require(j < keys.size());
    const size_t q = keys[j], cell = q / 8;
    require(cell < l.cells());
    const auto x = cell % l.width() - r.x, y = cell / l.width() - r.y;
    size_t local = y * r.width + x;
    if (l.plane()) {
      if (l.owner(cell) != owner)
        continue;
      auto it = std::lower_bound(owned.begin(), owned.end(), cell);
      require(it != owned.end() && *it == cell);
      local = static_cast<size_t>(it - owned.begin());
    } else if (x >= r.width or y >= r.height) {
      continue;
    }
    auto& s = scores[8 * local + q % 8];
    const auto weight = u / mix.denominator;
    s.influence = std::fma(weight, omega, s.influence);
    if (not boundary_only or s.boundary) {
      s.mixing = std::fma(weight, omega * mix.mixed, s.mixing);
    }
  }
}
std::optional<Colors> replacement(const Reply<Terminal>& row,
                                  DiffuseSignals signals) {
  require(row.status == Status::Completed);
  const auto& t = row.value;
  if (t.assessment == SourceAssessment::Crossing) {
    require(t.stop == PhotonStop::Source and
            std::abs(detail::length(t.sky) - 1.) < 1.e-9);
    return signals(t.sky);
  }
  if (t.assessment == SourceAssessment::ModelAbsent) {
    return Colors{};
  }
  require(t.assessment == SourceAssessment::Incomplete or
          t.assessment == SourceAssessment::NumericalMiss);
  return {};
}
}  // namespace ray_tracing::screen::diffuse
