// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace ray_tracing::screen {
namespace {
void check(bool ok) {
  if (not ok) {
    throw std::invalid_argument("Invalid diffuse geometry or window");
  }
}
uint64_t mix(uint64_t h, uint64_t x) { return (h ^ x) * 1099511628211ULL; }
uint64_t checksum(std::string_view bytes) {
  uint64_t h = 14695981039346656037ULL;
  for (unsigned char c : bytes) {
    h = mix(h, c);
  }
  return h;
}
bool sky_origin(Origin o) {
  return o == Origin::DirectSky or o == Origin::Reconstructed;
}
void append(std::string& s, uint64_t word) {
  s.append(reinterpret_cast<const char*>(&word), 8);
}
uint64_t read_word(const std::string& s, size_t i) {
  uint64_t w;
  std::memcpy(&w, s.data() + i, 8);
  return w;
}
}  // namespace
std::string DirectionId::signature() const {
  grid.size();
  check(not scene.empty() and not primary.empty() and
        (grid.panorama ? (not polar.empty() and primary != polar)
                       : polar.empty()));
  std::string s = grid.width * grid.height > (1UL << 24)
                      ? "C8-r0-v2/CT-screen-v1/frame-v1/f64/"
                      : "C8-r0-v1/CT-screen-v1/frame-v1/f64/";
  s += std::endian::native == std::endian::little ? "le" : "be";
  s += synthetic ? "/test" : "/physical";
  s += grid.panorama ? "/periodic-x" : "/clip";
  append(s, grid.width);
  append(s, grid.height);
  append(s, std::bit_cast<uint64_t>(grid.focal));
  for (const auto* field : {&scene, &primary, &polar}) {
    append(s, field->size());
    s += *field;
  }
  return s;
}
void DirectionBlock::validate() const {
  id.signature();
  const auto& g = id.grid;
  check(first_row <= g.height and rows.size() % (8 * g.width) == 0 and
        rows.size() <= (g.height - first_row) * 8 * g.width);
  for (const auto& r : rows) {
    const auto d = r.decision;
    if (d == Decision::Sky) {
      check(r.origin == Origin::Reconstructed);
    } else if (d == Decision::Capture) {
      check(r.origin == Origin::Dark);
    } else if (d == Decision::Outside) {
      check(r.origin == Origin::Unknown);
    } else {
      check(d == Decision::Missing or d == Decision::Conflict or
            d == Decision::Withheld);
      check(r.origin == Origin::Unknown or r.origin == Origin::DirectCapture or
            r.origin == Origin::DirectSky);
    }
    if (sky_origin(r.origin)) {
      const auto& n = r.n;
      check(std::abs(n[0] * n[0] + n[1] * n[1] + n[2] * n[2] - 1.) < 1.e-10);
    }
  }
}
std::string DirectionBlock::pack() const {
  validate();
  auto s = id.signature();
  s.reserve(s.size() + 24 + 34 * rows.size());
  append(s, first_row);
  append(s, rows.size());
  for (const auto& r : rows) {
    append(s, r.owner);
    s.push_back(static_cast<char>(static_cast<int>(r.decision) + 4));
    s.push_back(static_cast<char>(r.origin));
    for (double x : r.n) {
      append(s, std::bit_cast<uint64_t>(x));
    }
  }
  append(s, checksum(s));
  return s;
}
DirectionBlock DirectionBlock::unpack(const DirectionId& expected, size_t first,
                                      const std::string& s) {
  auto header = expected.signature();
  auto i = header.size();
  check(s.starts_with(header) and s.size() >= i + 24 and
        read_word(s, i) == first);
  const auto n = read_word(s, i + 8);
  check(n <= expected.grid.size() and s.size() == i + 24 + 34 * n);
  check(checksum(std::string_view(s).substr(0, s.size() - 8)) ==
        read_word(s, s.size() - 8));
  DirectionBlock b{expected, first, {}};
  b.rows.resize(n);
  i += 16;
  for (auto& r : b.rows) {
    r.owner = read_word(s, i);
    i += 8;
    r.decision = static_cast<Decision>(static_cast<int>(s[i++]) - 4);
    r.origin = static_cast<Origin>(s[i++]);
    for (double& x : r.n) {
      x = std::bit_cast<double>(read_word(s, i));
      i += 8;
    }
  }
  b.validate();
  return b;
}
Colors diffuse_skies(Vector n) { return DiffuseSignals{}(n); }
Colors DiffuseSignals::operator()(Vector n) const {
  const auto [x, y, z] = n;
  constexpr double phase = .8967647579746446;
  constexpr double degree = std::numbers::pi / 180;
  Colors result{1.};
  if (direction) {
    result[1] = .5 + .4 * x;
    result[2] = .5 + .4 * y;
    result[3] = .5 + .4 * z;
  }
  if (checker) {
    const double cells = std::floor(std::atan2(y, x) / degree) +
                         std::floor(std::atan2(z, std::hypot(x, y)) / degree);
    result[4] = std::fmod(cells, 2.) == 0. ? 1. : 0.;
  }
  if (band) {
    const double c = .5 + .5 * std::sin(7 * x + 4 * y - 5 * z + phase +
                                        1.5 * std::sin(13 * y + 7 * z));
    const double a =
        std::sin(2500 * z + 1650 * x + 33 * std::sin(29 * x - 16 * y) + phase);
    const double f = std::exp(-14 * a * a);
    const double p =
        .5 + .5 * std::sin(840 * y - 550 * x + 25 * std::cos(22 * z + 9 * y));
    result[5] = .025 + .61 * c * c + .33 * f;
    result[6] = .045 + .37 * p + .45 * f * c;
    result[7] = .12 + .48 * (1 - c) + .30 * f + .085 * p;
  }
  return result;
}
double gaussian_weight(double dx, double dy) {
  const double r2 = dx * dx + dy * dy;
  return r2 <= 4. ? std::exp(-r2) : 0.;
}
uint8_t display_channel(double value, double exposure) {
  check(std::isfinite(value) and std::isfinite(exposure) and exposure >= 0.);
  return static_cast<uint8_t>(
      std::nearbyint(255 * std::sqrt(std::clamp(value * exposure, 0., 1.))));
}
LightBlock shade(const DirectionBlock& block, SkyFunction sky, int threads) {
  block.validate();
  check(threads > 0 and sky != nullptr);
  const auto& g = block.id.grid;
  const auto pos =
      g.positions(block.first_row * 8 * g.width, block.rows.size(), threads);
  LightBlock out{block.id, block.first_row};
  out.rows.resize(block.rows.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < out.rows.size(); ++i) {
    const auto& r = block.rows[i];
    out.rows[i] = {pos[i], r.origin,
                   sky_origin(r.origin) ? sky(r.n) : Colors{}};
  }
  return out;
}
std::vector<FilteredPixel> gather(const DirectionId& id, Tile tile,
                                  std::span<const LightBlock* const> blocks,
                                  int threads, bool audit) {
  const auto sig = id.signature();
  const auto& g = id.grid;
  const size_t left = tile.x, top = tile.y, w = tile.width, h = tile.height;
  check(threads > 0 and left <= g.width and top <= g.height and
        w <= g.width - left and h <= g.height - top);
  if (w == 0 or h == 0) {
    return {};
  }
  const size_t low = top > 2 ? top - 2 : 0,
               high = std::min(top + h + 2, g.height);
  std::vector<const Source*> lines(high - low, nullptr);
  for (auto* b : blocks) {
    check(b != nullptr and b->id.signature() == sig and
          b->first_row <= g.height and b->rows.size() % (8 * g.width) == 0);
    const auto end = b->first_row + b->rows.size() / (8 * g.width);
    check(end <= g.height);
    for (auto y = std::max(low, b->first_row); y < std::min(end, high); ++y) {
      check(lines[y - low] == nullptr);
      lines[y - low] = b->rows.data() + (y - b->first_row) * 8 * g.width;
    }
  }
  for (auto* line : lines) {
    check(line != nullptr);
  }
  std::vector<FilteredPixel> result(w * h);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < w * h; ++i) {
    auto& out = result[i];
    const size_t x = left + i % w, y = top + i / w;
    out.omega = g.solid_angle(x, y);
    for (size_t sy = y > 2 ? y - 2 : 0; sy < std::min(g.height, y + 3); ++sy) {
      const int width = static_cast<int>(g.width);
      const int start = static_cast<int>(x) - 2;
      for (int col = start; col < start + (g.panorama ? std::min(width, 5) : 5);
           ++col) {
        if (not g.panorama and (col < 0 or col >= width)) {
          continue;
        }
        const size_t sx = static_cast<size_t>((col % width + width) % width);
        const auto* cell = lines[sy - low] + 8 * sx;
        for (size_t j = 0; j < 8; ++j) {
          const auto& a = cell[j];
          double dx = a.pixel[0] - (x + .5);
          if (g.panorama) {
            dx -= width * std::nearbyint(dx / width);
          }
          const double dy = a.pixel[1] - (y + .5);
          const double weight = gaussian_weight(dx, dy);
          if (weight == 0.) {
            continue;
          }
          if (audit) {
            out.membership =
                mix(mix(out.membership, 8 * (sy * g.width + sx) + j),
                    std::bit_cast<uint64_t>(weight));
          }
          ++out.members;
          out.weight += weight;
          out.fractions[static_cast<size_t>(a.origin)] += weight;
          for (size_t k = 0; k < a.light.size(); ++k) {
            out.intensity[k] += weight * a.light[k];
          }
        }
      }
    }
    for (auto& f : out.fractions) {
      f /= out.weight;
    }
    for (size_t k = 0; k < out.intensity.size(); ++k) {
      auto& a = out.intensity[k];
      a = out.fractions[4] > 0 ? std::numeric_limits<double>::quiet_NaN()
                               : a / out.weight;
      out.flux[k] = a * out.omega;
    }
  }
  return result;
}
}  // namespace ray_tracing::screen
