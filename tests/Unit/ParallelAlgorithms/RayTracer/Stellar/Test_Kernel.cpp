// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Kernel.hpp"
#include "OrderedRuns.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace stellar;
constexpr Id key = (Id{1} << 63) + 1;
void check(bool value) {
  if (!value)
    throw std::runtime_error("Stellar check failed");
}
template <class F>
void fails(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}
Vector normalize(Vector a) {
  double length = std::hypot(a[0], a[1], a[2]);
  for (double& x : a)
    x /= length;
  return a;
}
Vector forward(const std::vector<Site>& p, double x, double y) {
  Vector n{};
  for (size_t i = 0; i < 3; ++i) {
    const auto v = normalize(p[i].prediction.direction);
    for (size_t j = 0; j < 3; ++j)
      n[j] += v[j] * (i == 0 ? 1 - x - y : i == 1 ? x : y);
  }
  return normalize(n);
}
Query catalog(std::vector<Source> rows, bool filter = false) {
  return [rows, filter](const Vector& c, double radius, const Sink& emit) {
    for (const auto& row : rows) {
      const auto v = normalize(row.direction);
      if (!filter or
          std::hypot(v[0] - c[0], v[1] - c[1], v[2] - c[2]) <= radius)
        emit(row);
    }
    return true;
  };
}
template <class Map>
double density(Map map, double h) {
  auto a = map(h, 0), b = map(-h, 0), c = map(0, h), d = map(0, -h);
  for (size_t i = 0; i < 3; ++i) {
    a[i] -= b[i];
    c[i] -= d[i];
  }
  return std::hypot(a[1] * c[2] - a[2] * c[1], a[2] * c[0] - a[0] * c[2],
                    a[0] * c[1] - a[1] * c[0]) /
         (4 * h * h);
}
double integral(double x) {
  // Composite Simpson, independent of erf.
  const double k = 4 * std::log(2.) / 2.25;
  double sum = 0;
  for (int i = 0; i <= 1024; ++i) {
    double d = x + i / 1024.;
    sum += (i == 0 or i == 1024 ? 1 : i % 2 ? 4 : 2) * std::exp(-k * d * d);
  }
  return sum * std::sqrt(k / std::acos(-1.)) / 3072;
}
// Each triangle lies in one floor bin. Test the inverse stencil at each
// destination, independently of the kernel's rectangle intersection.
void rejected_support() {
  struct Bin {
    int x, y;
    unsigned reason;
  };
  const Box whole{3, 7, 20, 18};
  auto run = [&](const std::vector<Bin>& bins, bool split) {
    std::vector<Site> sites;
    std::vector<Cell> cells;
    size_t captured = 0;
    for (auto bin : bins) {
      const size_t i = sites.size();
      const State state =
          bin.reason == capture ? State::captured : State::unavailable;
      captured += state == State::captured;
      sites.push_back({i, bin.x + .125, bin.y + .125, {state, {}}});
      sites.push_back({i + 1, bin.x + .875, bin.y + .125, {state, {}}});
      sites.push_back({i + 2, bin.x + .125, bin.y + .875, {state, {}}});
      cells.push_back({100 + i, {i, i + 1, i + 2}});
    }
    auto verify = [&](Box box, std::vector<unsigned>& assembled) {
      const auto result = render({20, 18, 100, box, {-4, -4, 24, 22}}, sites,
                                 cells, catalog({}));
      check(result.incomplete and
            result.rejected[0] == bins.size() - captured and
            result.rejected[1] == captured and result.rejected[2] == 0);
      size_t j = 0;
      for (int y = box.top; y < box.bottom; ++y)
        for (int x = box.left; x < box.right; ++x, ++j) {
          unsigned expected = 0;
          for (auto bin : bins)
            if (std::abs(x - bin.x) <= 4 and std::abs(y - bin.y) <= 4)
              expected |= bin.reason;
          check(result.mask[j] == expected and result.pixels[j] == Vector{});
          auto& pixel = assembled[(y - whole.top) * 17 + x - whole.left];
          check(pixel == 255);
          pixel = result.mask[j];
        }
    };
    std::vector<unsigned> mono(17 * 11, 255);
    verify(whole, mono);
    if (split) {
      std::vector<Box> tiles{
          {3, 7, 16, 16}, {16, 7, 20, 16}, {3, 16, 16, 18}, {16, 16, 20, 18}};
      for (int pass = 0; pass < 2; ++pass) {
        std::vector<unsigned> joined(mono.size(), 255);
        for (auto tile : tiles)
          verify(tile, joined);
        check(joined == mono);
        std::reverse(tiles.begin(), tiles.end());
      }
    }
    return mono;
  };
  // Exterior, exact contact and one-pixel penetration on all four sides.
  for (int x : {-3, -2, -1, 11, 23, 24, 25})
    for (int y : {1, 2, 3, 11, 21, 22, 23})
      run({{x, y, capture}}, false);
  const auto corner = run({{-1, 3, missing}}, false);
  check(corner.front() == missing and
        std::count(corner.begin(), corner.end(), missing) == 1);
  const auto overlap = run({{15, 15, capture},
                            {16, 16, missing},
                            {-2, 10, capture},
                            {11, 8, missing}},
                           true);
  check(overlap[9 * 17 + 13] == (capture | missing) and overlap.front() == 0);
}

Primary identity(double x, double y, double focal) {
  auto n = normalize({x, focal, -y});
  auto a = normalize({focal, -x, 0});
  Vector b{-n[2] * a[1], n[2] * a[0], n[0] * a[1] - n[1] * a[0]};
  return {{State::valid, n}, n, {a, b}, {a, b}};
}
void hybrid() {
  double low = 2, high = 0, sum = 0;
  for (int i = 0; i < 512; ++i)
    for (int j = 0; j < 512; ++j) {
      double f = 0;
      for (int x = -2; x <= 2; ++x)
        for (int y = -2; y <= 2; ++y)
          f += beam_weight(x - i / 512., y - j / 512.);
      low = std::min(low, f);
      high = std::max(high, f);
      sum += f;
      if (i % 256 == 0 && j % 256 == 0)
        std::cout << i << " " << j << " " << f << "\n";
    }
  double mean = sum / (512 * 512);
  std::cout.precision(15);
  std::cout << "phase " << low << " " << high << " " << mean << " "
            << (high - low) / mean << "\n";
  check(std::abs(mean - 1) < .001 && high - low <= .02 * mean);
  check(beam_weight(2, 0) > 0 && beam_weight(2 - 1.e-10, 0) > 0 &&
        beam_weight(2 + 1.e-10, 0) == 0);
  Settings s{17, 17, 100, {0, 0, 17, 17}, {-4, -4, 21, 21}};
  auto b = identity(0, 0, 100);
  auto n = normalize({.004, 1, -.003});
  for (auto m : {std::array<double, 4>{1, 0, 0, 1},
                 {2, 0, 0, 3},
                 {1, .5, 0, 1},
                 {0, -1, 1, 0},
                 {-1, 0, 0, 1}}) {
    auto [a, c, d, e] = m;
    b.columns = {Vector{a, 0, -d}, Vector{c, 0, -e}};
    auto r = inverse(s, 8, 8, b, n);
    double det = a * e - c * d;
    check(r.failure == Failure::none && r.parity == (det > 0 ? 1 : -1) &&
          std::abs(r.mu - 1 / std::abs(det)) < 1.e-12 &&
          std::abs(r.dx - (.4 * e - .3 * c) / det) < 1.e-12 &&
          std::abs(r.dy - (.3 * a - .4 * d) / det) < 1.e-12);
    if (det == 6)
      check(beam_weight(r.dx, r.dy) > beam_weight(.4, .3));
  }
  b.columns[1] = {1, 0, 1.e-12};
  check(inverse(s, 8, 8, b, n).failure == Failure::condition);
  b = identity(6, 7, 100);
  check(inverse(s, 14, 15, b, {0, -1, 0}).failure == Failure::chart);
  for (int k : {0, 1}) {
    auto at = [&](double h) {
      return inverse(s, 14, 15, b,
                     identity(6 + (k ? 0 : h), 7 + (k ? h : 0), 100).launch);
    };
    auto p = at(.001), m = at(-.001);
    check(std::abs(p.mu - 1) < 1.e-12 &&
          std::abs((p.dx - m.dx) / .002 - (1 - k)) < 1.e-7 &&
          std::abs((p.dy - m.dy) / .002 - k) < 1.e-7);
  }
  s.focal = 1.e6;  // Affine limit, perspective curvature below 1e-10 px.
  // Symmetric vertices have equal lengths, so the triangle is exactly
  // perspective. At the optical center its angular magnification is one.
  std::vector<Site> sites;
  for (double y : {8., 9.})
    for (double x : {8., 9.})
      sites.push_back(
          {sites.size(), x, y, {State::valid, {x - 8.5, s.focal, 8.5 - y}}});
  std::vector<Cell> cells{{1, {0, 1, 2}}, {2, {1, 3, 2}}};
  Vector center{0, 1, 0};
  auto query =
      catalog({{key, center, {1, 1, 1}}, {key + 1, center, {1, 1, 1}}});
  auto control = render(s, sites, cells, query);
  auto primary = [&](Id id) {
    return identity(double(id % 17) - 8, double(id / 17) - 8, s.focal);
  };
  s.hybrid = HybridBeam{primary};
  auto whole = render(s, sites, cells, query);
  const size_t count = whole.pending_pairs;
  for (size_t n : {size_t{1}, size_t{2}, size_t{5}, count - 1, count}) {
    auto varied = s;
    varied.hybrid->batch = n;
    size_t observed = 0;
    varied.hybrid->observe = [&](const Deposit&) { ++observed; };
    const auto result = render(varied, sites, cells, query);
    check(result.pair_peak == n && observed == count &&
          result.pixels == whole.pixels && result.retained == whole.retained &&
          result.mask == whole.mask && result.beam_counts == whole.beam_counts);
    varied.hybrid->observe = [&](const Deposit&) {
      if (--observed == 0)
        throw std::runtime_error("late");
    };
    fails([&] { render(varied, sites, cells, query); });
    check(observed == 0);
  }
  s.hybrid->batch = pair_limit + 1;
  fails([&] { render(s, sites, cells, query); });
  s.hybrid->batch = 1;
  check(whole.images == 2 && !whole.incomplete &&
        std::abs(whole.pixels[144][0] - 2 * beam_weight(0, 0)) < 1.e-12);
  for (int j = 0; j < 17; ++j)
    for (int i = 0; i < 17; ++i) {
      auto r = inverse(s, i, j, primary(j * 17 + i), center);
      // Test-only matched filter on the receiving inverse.
      double expected =
          std::abs(i - 8) <= 4 && std::abs(j - 8) <= 4
              ? 2 * r.mu * integral(-.5 - r.dx) * integral(-.5 - r.dy)
              : 0;
      check(std::abs(expected - control.pixels[17 * j + i][0]) < 1.e-9);
    }
  for (int order : {1, -1})
    for (int k = 0; k < 4; ++k) {
      int q = order == 1 ? k : 3 - k;
      int l = (q % 2) * 8, t = (q / 2) * 8;
      auto tile = s;
      tile.tile = {l, t, l ? 17 : 8, t ? 17 : 8};
      auto part = render(tile, sites, cells, query);
      size_t z = 0;
      for (int y = t; y < tile.tile.bottom; ++y)
        for (int x = l; x < tile.tile.right; ++x, ++z)
          check(whole.pixels[y * 17 + x] == part.pixels[z] &&
                whole.mask[y * 17 + x] == part.mask[z]);
    }
  for (size_t i = 0; i < 3; ++i) {
    auto v = sites[i];
    v.id += 4;
    sites.push_back(v);
  }
  cells.push_back({3, {4, 5, 6}});
  auto conflict = render(s, sites, cells, query);
  check(conflict.beam_counts[9] > 0 && conflict.pixels[144][0] == 0 &&
        conflict.mask[144]);
  // Two sheets with opposite parity. On the right the ray points back
  // towards the same source at x = 14.5. The branch centers are disjoint.
  for (size_t i = 4; i < 7; ++i) {
    sites[i].x += 6;
    sites[i].prediction.direction[0] *= -1;
  }
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    if (id % 17 > 11) {
      a.sky.direction =
          identity(14. - double(id % 17), double(id / 17) - 8, s.focal).launch;
      a.columns =
          identity(14. - double(id % 17), double(id / 17) - 8, s.focal).columns;
      for (auto& z : a.columns[0])
        z = -z;
    }
    return a;
  };
  auto two = render(s, sites, cells, query);
  check(two.images == 4 && two.pixels[144][0] > 0 && two.pixels[150][0] > 0 &&
        two.beam_counts[9] == 0);
  for (size_t i = 4; i < 7; ++i) {
    sites[i].x -= 6;
    sites[i].prediction.direction[0] *= -1;
  }
  s.hybrid->primary = primary;
  sites[4].correction = Answer{State::captured, {}};
  auto overlap = render(s, sites, cells, query);
  check(overlap.mask[144] == capture && overlap.pixels == whole.pixels);
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    a.sky.state = State::unavailable;
    return a;
  };
  check(render(s, sites, cells, query).beam_counts[1] > 0);
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    std::swap(a.columns[0], a.columns[1]);
    return a;
  };
  check(render(s, sites, cells, query).beam_counts[6] > 0);
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    a.sky.state = State::captured;
    return a;
  };
  check(render(s, sites, cells, query).beam_counts[2] > 0);
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    a.columns[0][0] = std::numeric_limits<double>::quiet_NaN();
    return a;
  };
  check(render(s, sites, cells, query).beam_counts[3] > 0);
  s.hybrid->primary = [&](Id id) {
    auto a = primary(id);
    for (auto& z : a.columns[0])
      z *= 2;
    return a;
  };
  auto stretched = render(s, sites, cells, query);
  check(stretched.beam_counts[7] > 0 &&
        std::abs(stretched.pixels[144][0] - beam_weight(0, 0)) < 1.e-12);
  // The exact vertex keeps the seed fixed while a purchased neighbor
  // independently contradicts the center derivative.
  s.hybrid->primary = primary;
  sites[1].correction = sites[1].prediction;
  sites[1].correction->direction[0] += .4;
  auto vertex = catalog({{key, sites[0].prediction.direction, {1, 1, 1}}});
  auto inconsistent = render(s, sites, {cells.front()}, vertex);
  check(inconsistent.images == 1 && inconsistent.beam_counts[8] > 0);
}
void exercise() {
  Settings s{16, 16, 100, {0, 0, 16, 16}, {-4, -4, 20, 20}};
  std::vector<Site> p{{1, 8, 8, {State::valid, {0, 0, 2}}},
                      {2, 9, 8, {State::valid, {.01, 0, 1}}},
                      {3, 8, 9, {State::valid, {0, .01, 1}}},
                      {4, 9, 9, {State::valid, {.01, .01, 1}}}};
  const Cell first{4, {0, 1, 2}}, second{2, {1, 3, 2}};
  std::vector<Cell> cells{first, second};
  Source star{key, {0, 0, 1}, {1, 2, 3}};
  auto single = [&](const Source& a) {
    Image image{};
    check(render(s, p, {first}, catalog({a}), [&](auto i) {
            image = i;
          }).images == 1);
    return image;
  };
  check(std::abs(single(star).mu - 1.0001) < 1.e-12);
  // Equal-length symmetric launch plane gives the exact identity at centre.
  auto base = p;
  p[0].prediction.direction = {-.005, -.005, 1};
  p[1].prediction.direction = {.005, -.005, 1};
  p[2].prediction.direction = {-.005, .005, 1};
  for (auto& a : p) {
    a.x -= .5;
    a.y -= .5;
  }
  check(std::abs(single(star).mu - 1) < 1.e-12);
  for (auto& a : p)
    a.prediction.direction[0] *= -2;
  check(single(star).parity == -1 and std::abs(single(star).mu - .5) < 1.e-12);
  p = base;
  p[1].prediction.direction = {.012, .002, 1};
  p[2].prediction.direction = {-.001, .018, 1};
  for (auto& a : p) {
    a.x += 3;
    a.y -= 4;
  }
  star.direction = forward(p, .2, .35);
  auto image = single(star);
  check(image.source == key and image.parity == 1 and
        std::hypot(image.x - 11.2, image.y - 4.35) < 1.e-9);
  for (double h : {.001, .0001}) {
    double expected =
        density([](double x,
                   double y) { return normalize({x + 3.2, y - 3.65, 100}); },
                h) /
        density([&](double x, double y) { return forward(p, .2 + x, .35 + y); },
                h);
    check(std::abs(image.mu / expected - 1) < 1.e-6);
  }
  for (auto& a : p) {
    auto& v = a.prediction.direction;
    v = {-v[2], v[1], v[0]};
  }
  star.direction = forward(p, .2, .35);
  check(std::abs(single(star).mu - image.mu) < 1.e-12);
  p = base;
  for (auto v : {Vector{.005, .005, 1}, Vector{.01, 0, 1}}) {
    star.direction = v;
    auto a = render(s, p, cells, catalog({star}, true),
                    [](auto i) { check(i.cell == 2); });
    std::reverse(cells.begin(), cells.end());
    auto b = render(s, p, cells, catalog({star}));
    check(a.images == 1 and b.images == 1 and a.pixels == b.pixels);
  }
  star.direction = {-.001, 0, 1};
  check(render(s, p, cells, catalog({star})).images == 0);
  star.direction = forward(p, .2, .3);
  auto other = star;
  other.id++;
  auto q = catalog({star, other}, true);
  auto split = [&](const Vector&, double, const Sink& emit) {
    for (auto batch : {std::vector<Source>{star}, std::vector<Source>{other}})
      for (const auto& a : batch)
        emit(a);
    return true;
  };
  check(render(s, p, cells, split).pixels == render(s, p, cells, q).pixels);
  s.split_exterior = true;
  auto full = render(s, p, cells, q);
  check(full.interior == full.pixels);
  check(full.images == 2 and !full.incomplete and full.tail[0] > 0);
  double mu = single(star).mu;
  for (int j = 0; j < 16; ++j)
    for (int i = 0; i < 16; ++i) {
      double w = i >= 4 and i <= 12 and j >= 4 and j <= 12
                     ? integral(i - 8.2) * integral(j - 8.3)
                     : 0;
      for (size_t k = 0; k < 3; ++k)
        check(std::abs(full.pixels[16 * j + i][k] - 2 * (k + 1) * mu * w) <
              1.e-12);
    }
  for (int y : {0, 8})
    for (int x : {0, 8}) {
      auto tile = s;
      tile.tile = {x, y, x + 8, y + 8};
      auto a = render(tile, p, cells, q);
      for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i)
          check(a.pixels[8 * j + i] == full.pixels[16 * (j + y) + i + x]);
      for (size_t k = 0; k < 3; ++k)
        check(a.adjacent[k] > 0 and
              std::abs((a.adjacent[k] + a.retained[k] + a.tail[k]) /
                           (2 * (k + 1) * mu) -
                       1) < 1.e-12);
    }
  auto dup = p;
  for (auto a : base) {
    a.x += .1;
    a.id += 4;
    dup.push_back(a);
  }
  check(render(s, dup, {first, {8, {4, 5, 6}}}, catalog({star})).images == 2);
  for (auto& a : p)
    a.x -= 9;
  auto cut = render(s, p, cells, q);
  check(cut.exterior == cut.pixels);
  check(cut.clipped[0] > 0 and cut.retained[0] > 0);
  p = base;
  p[3].correction = Answer{State::captured, {}};
  auto spill = render(s, p, cells, q);
  check(spill.mask[136] == capture and spill.pixels[136][0] > 0);
  p[0].correction = Answer{};
  check(render(s, p, cells, q).images == 0);
  p[0].prediction = {};
  p[0].correction = base[0].prediction;
  check(render(s, p, cells, q).images == 2);
  p = base;
  auto empty = catalog({});
  check(!render(s, p, cells, empty).incomplete);
  auto limited = s;
  limited.coverage = s.tile;
  check(render(limited, p, cells, empty).mask[0] == halo);
  check(render(s, p, cells, [](auto&, double, auto&) {
          return false;
        }).rejected[6] == 2);
  p[1].prediction.direction = {1.e-15, 0, 1};
  check(render(s, p, {first}, empty).rejected[4] == 1);
  p[1].prediction.direction = {0, 0, 1};
  check(render(s, p, {first}, empty).rejected[4] == 1);
  for (double x : {.044999, .045001}) {
    p[1].prediction.direction = {std::sin(x), 0, std::cos(x)};
    p[2].prediction.direction = {.02, .001, 1};
    check(render(s, p, {first}, empty).incomplete == (x > .045));
  }
  p = base;
  p[1].x = 8;
  check(render(s, p, {first}, empty).rejected[2] == 1);
  p = base;
  fails([&] { render(s, p, {first, first}, q); });
  fails([&] { render(s, p, cells, catalog({star, star})); });
  limited.max_candidates = 1;
  fails([&] { render(limited, p, cells, q); });
  limited.max_pixels = 1;
  fails([&] { render(limited, p, cells, q); });
  star.xyz = {};
  check(render(s, p, cells, catalog({star})).pixels ==
        render(s, p, cells, empty).pixels);
  star.xyz[1] = -1;
  fails([&] { single(star); });
}
}  // namespace
int main() {
  using namespace stellar;
  rejected_support();
  exercise();
  // An omitted or duplicated key fails the independent ordered oracle.
  std::vector<Id> buffer;
  buffer.reserve(2);
  auto oracle = [&](std::vector<Id> input) {
    stellar::detail::OrderedRuns runs(buffer, 2, 5, std::less<Id>{});
    for (auto id : input)
      runs.push(id);
    Id next = 0;
    check(runs.finish([&](Id id) { return id == ++next; }) && next == 5);
  };
  fails([&] { oracle({3, 1, 4, 2}); });
  fails([&] { oracle({3, 1, 4, 2, 3}); });
  fails([&] { oracle({3, 1, 4, 2, 5, 6}); });
  oracle({3, 1, 4, 2, 5});
  hybrid();
  std::cout << "Stellar kernel checks passed\n";
}
