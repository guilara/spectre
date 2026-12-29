// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/Replay.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/GroupedImage.hpp"

namespace screen_tiles {
namespace {
using namespace ray_tracing;
using namespace ray_tracing::screen;
using namespace ray_tracing::screen::diffuse;
using A = SourceAssessment;

constexpr double pi = std::numbers::pi;
void check(bool condition,
           const char* reason = "ScreenTiles validation failed") {
  if (!condition)
    throw std::invalid_argument(reason);
}
bool bought(size_t mode, size_t q) {
  return mode == 2 || (mode == 1 && q % 97 == 0);
}
// Only called from the owning service or the independent scalar check.
Center center(const Partition& l, size_t p) {
  auto x = p % l.width(), y = p / l.width();
  double u = 2 * pi * ((x + .5) / l.width() - .5),
         t = pi * (y + .5) / l.height();
  Center c{};
  c.launch = {sin(t) * sin(u), sin(t) * cos(u), cos(t)};
  c.axes = {
      {{cos(u), -sin(u), 0}, {cos(t) * sin(u), cos(t) * cos(u), -sin(t)}}};
  if ((x + 3 * y) % 89 < 7 || ((x < 3 || x + 3 >= l.width()) && y % 13 < 6)) {
    c.result.assessment = A(1 + p % 3);
    return c;
  }
  c.result = {A::Crossing, PhotonStop::Source, c.launch};
  c.columns = c.axes;
  for (auto& b : c.columns[0])
    b *= .25 + double(p % 17) * .03;
  c.reason = DerivativeReason::Valid;
  return c;
}
diffuse::Reply<Terminal> synthetic_direct(size_t q) {
  Terminal t{};
  if ((q / 97) % 5 != 0)
    t = {A::Crossing, PhotonStop::Source, {0., .6, .8}};
  return {q, {}, Status::Completed, t};
}
void check_pixel(size_t mode, const Partition& l, size_t p,
                 const Pixel& pixel) {
  int w = static_cast<int>(l.width()), h = static_cast<int>(l.height()),
      x = static_cast<int>(p) % w, y = static_cast<int>(p) / w;
  std::array<long double, 8> light{};
  long double den = 0, unknown = 0;
  C8 grid{l.width(), l.height(), true, 0};
  for (int j = -2; j <= 2; ++j)
    for (int i = -2; i <= 2; ++i) {
      int a = x + i, b = y + j;
      bool flip = b < 0 || b >= h;
      if (flip) {
        a += w / 2;
        b = b < 0 ? -b - 1 : 2 * h - 1 - b;
      }
      a = (a + w) % w;
      auto c = center(l, static_cast<size_t>(b * w + a));
      for (size_t slot = 0; slot < 8; ++slot) {
        size_t q = 8 * (static_cast<size_t>(b * w + a)) + slot;
        auto [u, v] = grid.position(q);
        double dx = i + (u - a - .5), dy = j + (flip ? -1 : 1) * (v - b - .5),
               r = dx * dx + dy * dy;
        if (r > 4.)
          continue;
        double mass = exp(-r) * sin(pi * v / h);
        den += mass;
        Vector n{};
        if (bought(mode, q)) {
          auto z = synthetic_direct(q);
          if (z.value.assessment != A::Crossing) {
            unknown += mass;
            continue;
          }
          n = z.value.sky;
        } else if (c.reason != DerivativeReason::Valid) {
          unknown += mass;
          continue;
        } else {
          double t = pi * v / h, phi = 2 * pi * (u / w - .5);
          Vector launch{sin(t) * sin(phi), sin(t) * cos(phi), cos(t)};
          double dot = screen::detail::dot(launch, c.launch);
          auto d = screen::detail::add(launch,
                                       screen::detail::scale(c.launch, -dot));
          double s = screen::detail::length(d);
          n = c.result.sky;
          for (size_t h1 = 0; h1 < 2; ++h1) {
            double fac = screen::detail::dot(c.axes[h1], d) * atan2(s, dot) / s;
            for (size_t z = 0; z < 3; ++z)
              n[z] += fac * c.columns[h1][z];
          }
          n = screen::detail::unit(n);
        }
        auto value = diffuse_skies(n);
        for (size_t z = 0; z < 8; ++z)
          light[z] += value[z] * mass;
      }
    }
  check(std::abs(unknown / den - pixel.unknown) < 1.e-12);
  for (size_t z = 0; z < 8; ++z)
    check(std::abs(light[z] / den - pixel.preview_zero[z]) < 1.e-10);
}
void summarize(const Config& c, size_t gen, const std::vector<Totals>& results,
               double elapsed) {
  Totals sum{};
  for (auto& t : results) {
    sum.pixels += t.pixels;
    sum.keys += t.keys;
    sum.taps += t.taps;
    sum.selected += t.selected;
    sum.dirty += t.dirty;
    sum.strict += t.strict;
    sum.scalar += t.scalar;
    sum.image ^= t.image;
    sum.geometry ^= t.geometry;
    sum.weight += t.weight;
    sum.mixing += t.mixing;
    sum.area_mixing += t.area_mixing;
  }
  double area = 4 * pi;
  if (c.layout().plane()) {
    const double f =
        .5 * c.width /
        std::tan(c.snapshot.frame->horizontal * (std::numbers::pi / 360.));
    const double u = .5 * c.width / f, v = .5 * c.height / f;
    area = 4 * std::atan2(u * v, std::sqrt(1 + u * u + v * v));
  }
  check(sum.pixels == c.width * c.height && sum.keys == c.keys() &&
            (c.mode >= 4 || sum.selected == (c.mode == 1 ? (sum.keys + 96) / 97
                                             : c.mode == 2 ? sum.keys
                                                           : 0)) &&
            std::abs(sum.weight - area) < 1.e-10 &&
            std::abs(sum.mixing - sum.area_mixing) < 1.e-10,
        "Screen coverage or closure failure");
  if (c.mode == 1 && c.width == 4096 && c.height == 3072) {
    check(sum.taps == 1264977075 && sum.selected == 1037766 &&
              sum.dirty == 9561636 && sum.strict == 7608818 &&
              sum.image == 0xc7620b19da6c9afULL &&
              sum.geometry == 0x3482c334b7f20f8fULL &&
              std::abs(sum.mixing - 1.121067968805078L) < 1.e-14 &&
              sum.scalar >= 36,
          "ScreenTiles 4K reference mismatch");
  }
  if (c.snapshot.region)
    grouped::publish(c);
  else if (c.snapshot.compact && !c.snapshot.image)
    compact_image::publish(c);
  std::printf(
      "%s,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%lx,%lx,%.16Lg,%.16Lg,%.16Lg,%"
      ".9g\n",
      c.snapshot.image ? "IMAGE_CHECKED" : "VALID", gen, results.size(),
      sum.pixels, sum.keys, sum.taps, sum.selected, sum.dirty, sum.strict,
      sum.scalar, sum.image, sum.geometry, sum.weight, sum.mixing,
      sum.area_mixing, elapsed);

  std::fflush(stdout);
}

void finish(const Config& c, size_t generation,
            const std::vector<Totals>& results, double elapsed) {
  if (c.mode == 3)
    finish_probe(c, generation, results, elapsed);
  else
    summarize(c, generation, results, elapsed);
}
Terminal direct(const Config& c, size_t q) {
  if (c.fault == 1)
    throw std::runtime_error("ScreenTiles synthetic batch failed");
  return synthetic_direct(q).value;
}
void after_service(Message& msg) {
  if (msg.config.fault == 2 && msg.destination == 0)
    msg.data.clear();
}
}  // namespace
const Provider example_provider{bought,      center,        direct,
                                check_pixel, after_service, advance_probe,
                                finish,      solve_member,  replay_member};
}  // namespace screen_tiles
