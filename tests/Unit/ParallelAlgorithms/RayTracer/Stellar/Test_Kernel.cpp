// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Kernel.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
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
  exercise();
  std::cout << "Stellar kernel checks passed\n";
}
