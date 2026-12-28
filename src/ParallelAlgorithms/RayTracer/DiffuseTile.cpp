// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <numbers>
#include <unordered_map>

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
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
Tile Partition::rectangle(size_t id) const {
  require(id < count_);
  const size_t x = (id % columns_) * side_, y = (id / columns_) * side_;
  return {x, y, std::min(side_, width_ - x), std::min(side_, height_ - y)};
}
size_t Partition::owner(size_t p) const {
  require(p < cells());
  return p / width_ / side_ * columns_ + p % width_ / side_;
}
size_t Partition::sample_owner(size_t key) const {
  require(key < product(cells(), 8));
  return owner(key / 8);
}
std::vector<size_t> Partition::pixels(size_t id, size_t halo) const {
  const auto r = rectangle(id);
  require(halo <= 2);
  if (halo != 0) {
    grid(*this);
  }
  std::vector<size_t> result;
  result.reserve(product(r.width + 2 * halo, r.height + 2 * halo));
  for (size_t j = 0; j < r.height + 2 * halo; ++j) {
    for (size_t i = 0; i < r.width + 2 * halo; ++i) {
      if (halo == 0) {
        result.push_back((r.y + j) * width_ + r.x + i);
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
PackedTaps::PackedTaps(std::span<const SphericalOccurrence> entries,
                       size_t key_count) {
  require(key_count == 0 or
          key_count - 1 <= std::numeric_limits<uint32_t>::max());
  const bool small =
      key_count == 0 or key_count - 1 <= std::numeric_limits<uint16_t>::max();
  if (small)
    narrow_.reserve(entries.size());
  else
    wide_.reserve(entries.size());
  weights_.reserve(entries.size());
  for (auto [key, weight] : entries) {
    require(key < key_count);
    if (small)
      narrow_.push_back(static_cast<uint16_t>(key));
    else
      wide_.push_back(static_cast<uint32_t>(key));
    weights_.push_back(weight);
  }
}

size_t PackedTaps::bytes(bool reserved) const {
  auto size = [reserved](const auto& v) {
    return (reserved ? v.capacity() : v.size()) * sizeof(*v.data());
  };
  return size(narrow_) + size(wide_) + size(weights_);
}

void PackedTaps::unpack(size_t offset,
                        std::span<SphericalOccurrence> result) const {
  require(offset <= weights_.size() and
          result.size() <= weights_.size() - offset);
  for (auto& e : result) {
    e = {wide_.empty() ? static_cast<size_t>(narrow_[offset])
                       : static_cast<size_t>(wide_[offset]),
         weights_[offset]};
    ++offset;
  }
}

namespace {
// Share only the candidate order. The digital shift is cell-specific.
// A direct-mapped table lives for one construction, never across grids.
constexpr auto candidate_offsets = [] {
  std::array<std::array<int, 2>, 25> result{};
  size_t n = 0;
  for (int j = -2; j <= 2; ++j)
    for (int i = -2; i <= 2; ++i)
      result[n++] = {i, j};
  return result;
}();
struct Samples {
  size_t cell = std::numeric_limits<size_t>::max();
  std::array<Point, 8> positions{};
  std::array<double, 8> sine{};
};
std::vector<SphericalOccurrence> template_row(const C8& grid,
                                              const SphericalFilter& geometry,
                                              size_t pixel,
                                              std::span<Samples> cache) {
  require(pixel < grid.size() / 8);
  const size_t x = pixel % grid.width, y = pixel / grid.width;
  if (x < 2 or y < 2 or x + 2 >= grid.width or y + 2 >= grid.height)
    return geometry.occurrences(pixel);
  constexpr double pi = std::numbers::pi;
  const double scale = 2 * pi * pi / (8. * grid.width * grid.height);
  std::vector<SphericalOccurrence> result;
  result.reserve(128);
  for (auto [i, j] : candidate_offsets) {
    const double a = (x + .5) + i, b = (y + .5) + j;
    const size_t cell =
        static_cast<size_t>(b) * grid.width + static_cast<size_t>(a);
    auto& block = cache[cell % cache.size()];
    if (block.cell != cell) {
      block.cell = cell;
      for (size_t slot = 0; slot < 8; ++slot) {
        block.positions[slot] = grid.position(8 * cell + slot);
        block.sine[slot] =
            std::sin(pi * block.positions[slot][1] / grid.height);
      }
    }
    for (size_t slot = 0; slot < 8; ++slot) {
      const auto [u, v] = block.positions[slot];
      const double kernel = gaussian_weight(i + (u - a), j + (v - b));
      if (kernel > 0. and v > 0.)
        result.push_back({8 * cell + slot, kernel * scale * block.sine[slot]});
    }
  }
  return result;
}
}  // namespace

Stencil::Stencil(const Partition& l, std::span<const size_t> pixels,
                 bool use_template)
    : geometry_(l.width(), l.height(), false),
      pixels_(pixels.begin(), pixels.end()) {
  require(std::is_sorted(pixels.begin(), pixels.end()) and
          std::adjacent_find(pixels.begin(), pixels.end()) == pixels.end());
  entries_.reserve(product(pixels.size(), 112));
  offsets_.reserve(pixels.size() + 1);
  std::unordered_map<size_t, size_t> index;
  index.reserve(pixels.size() * 2);
  offsets_.push_back(0);
  // Index each physical cell once. Use the mask to avoid requesting unused
  // slots.
  std::vector<Samples> cache(use_template ? 257 : 0);
  size_t largest_row = 0;
  for (size_t p : pixels) {
    auto row = use_template ? template_row(grid(l), geometry_, p, cache)
                            : geometry_.occurrences(p);
    largest_row =
        std::max(largest_row, row.capacity() * sizeof(SphericalOccurrence));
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
  scratch_bytes_ = cache.capacity() * sizeof(Samples) +
                   index.bucket_count() * sizeof(void*) +
                   index.size() * sizeof(decltype(index)::value_type) +
                   std::max(largest_row, cells.capacity() * sizeof(size_t));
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
size_t Stencil::compact() {
  require(not packed_);
  packed_.emplace(entries_, keys_.size());
  std::vector<SphericalOccurrence>{}.swap(entries_);
  return packed_->bytes(true);
}
std::span<const SphericalOccurrence> Stencil::taps(
    size_t row, std::span<SphericalOccurrence> scratch) const {
  if (not packed_)
    return taps(row);
  require(row < pixels_.size());
  const size_t count = offsets_[row + 1] - offsets_[row];
  require(count <= scratch.size());
  packed_->unpack(offsets_[row], scratch.first(count));
  return scratch.first(count);
}
size_t Stencil::storage() const {
  return sizeof(size_t) *
             (keys_.capacity() + pixels_.capacity() + offsets_.capacity()) +
         sizeof(SphericalOccurrence) * entries_.capacity() +
         (packed_ ? packed_->bytes(true) : 0);
}
std::span<const SphericalOccurrence> Stencil::taps(size_t row) const {
  require(not packed_ and row < pixels_.size());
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
  std::array<SphericalOccurrence, 200> scratch;
  const auto entries = taps(row, scratch);
  require(entries.size() <= buffer.size());
  size_t n = 0;
  for (auto [i, u] : entries) {
    buffer[n++] = {u, light[i]};
  }
  return filter_pixel(geometry_.area(pixels_[row]), std::span(buffer).first(n));
}
std::array<size_t, 4> neighbors(const Partition& l, size_t p) {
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
  const auto g = grid(l);
  const auto t = g.position(q);
  Prediction x{};
  x.assessment = c.result.assessment;
  x.sky.fill(std::numeric_limits<double>::quiet_NaN());
  if (c.reason == DerivativeReason::Valid) {
    require(x.assessment == SourceAssessment::Crossing);
    const auto y = predict_spherical(
        c.launch, SphericalFilter(g.width, g.height, false).direction(t),
        c.axes, c.result.sky, c.columns);
    x.sky = y.sky;
    x.excursion = y.excursion;
  }
  return x;
}
void transpose_row(const Partition& l, size_t owner, size_t p,
                   std::span<const SphericalOccurrence> taps,
                   std::span<const size_t> keys, Mixture mix,
                   std::span<Score> scores, bool boundary_only) {
  const auto r = l.rectangle(owner);
  require(scores.size() == 8 * r.width * r.height and mix.denominator > 0. and
          std::isfinite(mix.denominator) and mix.mixed >= 0. and
          mix.mixed <= 1.);
  const double omega = SphericalFilter(l.width(), l.height(), false).area(p);
  for (const auto [j, u] : taps) {
    require(j < keys.size());
    const size_t q = keys[j], cell = q / 8;
    require(cell < l.cells());
    const auto x = cell % l.width() - r.x, y = cell / l.width() - r.y;
    if (x >= r.width or y >= r.height) {
      continue;
    }
    auto& s = scores[8 * (y * r.width + x) + q % 8];
    const auto weight = u / mix.denominator;
    s.influence = std::fma(weight, omega, s.influence);
    if (not boundary_only or s.boundary) {
      s.mixing = std::fma(weight, omega * mix.mixed, s.mixing);
    }
  }
}
std::optional<Colors> replacement(const Reply<Terminal>& row) {
  require(row.status == Status::Completed);
  const auto& t = row.value;
  if (t.assessment == SourceAssessment::Crossing) {
    require(t.stop == PhotonStop::Source and
            std::abs(detail::length(t.sky) - 1.) < 1.e-9);
    return diffuse_skies(t.sky);
  }
  if (t.assessment == SourceAssessment::ModelAbsent) {
    return Colors{};
  }
  require(t.assessment == SourceAssessment::Incomplete or
          t.assessment == SourceAssessment::NumericalMiss);
  return {};
}
}  // namespace ray_tracing::screen::diffuse
