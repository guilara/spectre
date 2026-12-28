// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace {
using namespace ray_tracing;
namespace s = ray_tracing::screen;
using Grid = s::PerspectiveFilter;
using B = s::PerspectiveBoundary;
using A = SourceAssessment;
void check(bool ok) {
  if (not ok)
    throw std::runtime_error("Perspective reference mismatch");
}
template <class F>
void rejects(F f) {
  try {
    f();
  } catch (const std::logic_error&) {
    return;
  }
  throw std::runtime_error("Expected perspective rejection");
}
void geometry() {
  const Grid tiny(1, 1, 90., B::Margin);
  check(tiny.eligible() == 100 and tiny.margin());
  check(Grid(1, 1, 90., B::Clip).eligible() == 8);
  rejects([&] { tiny.sample_direction(200); });
  for (double angle : {-1., 0., 1.e-20, 179.99999999, 180., double(NAN)})
    rejects([&] { Grid g(1, 1, angle, B::Clip); });
  rejects([] { Grid g(0, 3, 30., B::Clip); });
  rejects([] { Grid g(1, 0, 30., B::Clip); });
  rejects([] { Grid g(1, 1, 30., static_cast<B>(17)); });
  rejects([] { Grid g(8192, 8192, 60., B::Margin); });
  check(Grid(8192, 8192, 60., B::Clip).cells() == (1UL << 26));
  rejects([] { Grid g(std::numeric_limits<size_t>::max(), 1, 30., B::Clip); });
  const Grid extended(4096, 4096, 60., B::Margin);
  check(extended.cell(-2, -2) == (1UL << 24));
  const auto first = extended.sample(8UL << 24);
  check(first[0] >= -2.5 and first[0] < -1.5 and first[1] >= -2.5 and
        first[1] < -1.5);
  check(Grid(8188, 8188, 60., B::Margin).cells() == (1UL << 26));
  for (size_t w : {1UL, 2UL, 7UL, 18UL})
    for (size_t h : {1UL, 3UL, 5UL}) {
      const Grid a(w, h, 90., B::Clip), b(w, h, 90., B::Margin);
      check(a.cells() == w * h and b.cells() == (w + 4) * (h + 4));
      std::set<size_t> ids;
      for (int y = -2; y < int(h) + 2; y++)
        for (int x = -2; x < int(w) + 2; x++) {
          auto c = b.cell(x, y);
          check(ids.insert(c).second and
                b.center(c) == s::Point{double(x), double(y)});
          if (c < w * h) {
            check(a.cell(x, y) == c and c == size_t(y) * w + size_t(x));
            for (size_t q = 8 * c; q < 8 * c + 8; q++) {
              auto u = s::C8{w, h, false, .5}.position(q);
              check(a.sample(q) == b.sample(q) and
                    a.sample(q) == s::Point{u[0] - .5, u[1] - .5});
            }
          } else
            rejects([&] { a.cell(x, y); });
        }
      check(ids.size() == b.cells());
      rejects([&] { b.cell(-3, 0); });
      rejects([&] { b.sample(8 * b.cells()); });
      rejects([&] { a.center(a.cells()); });
      rejects([&] { a.area(w * h); });
      rejects([&] { b.occurrences(w * h); });
      double total = 0.;
      for (size_t p = 0; p < w * h; p++) {
        check(a.area(p) > 0. and a.area(p) == b.area(p));
        total += a.area(p);
        for (const auto& g : {a, b}) {
          const auto taps = g.occurrences(p);
          size_t i = 0;
          const auto pt = g.center(p);
          for (int y = -4; y <= int(h) + 3; ++y)
            for (int x = -4; x <= int(w) + 3; ++x) {
              const int halo = g.cells() == w * h ? 0 : 2;
              if (x < -halo or x >= int(w) + halo or y < -halo or
                  y >= int(h) + halo)
                continue;
              for (size_t j = 0; j < 8; ++j) {
                const size_t q = 8 * g.cell(x, y) + j;
                const auto pos = g.sample(q);
                const double dx = pos[0] - pt[0], dy = pos[1] - pt[1],
                             r = dx * dx + dy * dy;
                if (r > 4.)
                  continue;
                double f = .5 * w;
                double length =
                    std::hypot(pos[0] + .5 - f, pos[1] + .5 - .5 * h, f);
                check(
                    taps.at(i).key == q and
                    std::abs(taps[i].weight * 8 * length * length * length / f -
                             std::exp(-r)) < 2.e-12);
                ++i;
              }
            }
          check(i > 0 and i == taps.size());
        }
      }
      double t = double(h) / w;
      check(std::abs(total - 4 * std::atan2(t, std::sqrt(2 + t * t))) < 2.e-12);
    }
}
void camera() {
  const Grid g(7, 5, 90., B::Margin);
  Camera cam({}, {0., 1., 0.}, {0., 0., 1.}, g.projection(), {7, 5}, true, 0.,
             0., 1, 1.);
  WrappedGr<gr::Solutions::Minkowski<3>> bg{};
  bg.initialize(cam.time_bounds(0));
  cam.initialize(0, bg);
  check(g.direction(cam, {3., 2.}).direction == s::Vector{0., 1., 0.});
  rejects([&] { Grid(7, 5, 60., B::Margin).direction(cam, {}); });
  rejects([&] { g.direction(cam, {-3., 0.}); });
  rejects([&] { g.direction(cam, {NAN, 0.}); });
  rejects([&] { Grid(7, 5, 90., B::Clip).direction(cam, {-.6, 0.}); });
  const auto clip = Grid(7, 5, 90., B::Clip);
  check(clip.direction(cam, clip.sample(0)).direction ==
        g.direction(cam, g.sample(0)).direction);
  for (auto pt : {s::Point{3., 2.}, s::Point{-.5, -.5}, g.sample(3),
                  g.sample(8 * g.cells() - 1)}) {
    const auto a = g.direction(cam, pt);
    const double x = pt[0] - 3., y = 2. - pt[1], f = 3.5,
                 r = std::hypot(x, y, f);
    const auto& m = a.pixel_jacobian;
    check(std::abs(m[0][0] * m[1][1] - m[1][0] * m[0][1] - f / (r * r * r)) <
          1.e-13);
    const auto pi = cam.launch_momentum(a.direction);
    check(std::abs(cam.launch_energy(a.direction) - 1.) < 1.e-14);
    for (size_t j = 0; j < 3; ++j) {
      check(std::abs(a.direction[j] - s::Vector{x, f, y}[j] / r) < 1.e-13);
      check(std::abs(pi.get(j) + a.direction[j]) < 1.e-13);
      for (size_t i = 0; i < 2; ++i) {
        auto v = cam.launch_variation(a.direction, a.tangents[i]);
        check(std::abs(v.get(j) + a.tangents[i][j]) < 1.e-13);
        double d =
            ((j == 2 * i ? 1. : 0.) - a.direction[j] * a.direction[2 * i]) *
            (i == 0 ? 1. : -1.) / r;
        check(std::abs(d - a.tangents[0][j] * m[0][i] -
                       a.tangents[1][j] * m[1][i]) < 1.e-13);
      }
    }
  }
}
void light() {
  Grid g(1, 1, 90., B::Margin);
  std::vector<s::diffuse::Terminal> rows(
      8 * g.cells(), {A::Crossing, PhotonStop::Source, {0., 1., 0.}});
  auto white = g.filter(0, rows);
  check(std::abs(white.flux[0] - 2 * std::numbers::pi / 3) < 1.e-13);
  const auto tap = g.occurrences(0).front();
  check(tap.key >= 8);
  auto& t = rows[tap.key];
  t = {A::ModelAbsent, PhotonStop::SupportEnd, {}};
  double fraction = tap.weight / white.denominator;
  check(std::abs(g.filter(0, rows).intensity[0] - (1. - fraction)) < 1.e-14);
  for (auto a : {A::Incomplete, A::NumericalMiss}) {
    t = {a, PhotonStop::TimeLimit, {}};
    auto out = g.filter(0, rows);
    check(out.unknown == fraction and std::isnan(out.intensity[0]) and
          std::isnan(out.flux[0]) and
          std::abs(out.preview_zero[0] + fraction - 1.) < 1.e-14);
  }
  t = {A::Crossing, PhotonStop::TimeLimit, {0., 1., 0.}};
  rejects([&] { g.filter(0, rows); });
  t = {};
  rejects([&] { g.filter(0, rows); });
  t = {A::Crossing, PhotonStop::Source, {}};
  rejects([&] { g.filter(0, rows); });
  t = {static_cast<A>(8), PhotonStop::TimeLimit, {}};
  rejects([&] { g.filter(0, rows); });
  rejects([&] { g.filter(0, rows, nullptr); });
  rows.pop_back();
  rejects([&] { g.filter(0, rows); });
}
}  // namespace
int main() {
  ray_tracing::EventDispatch denied(false);
  denied.start = -1.;
  geometry();
  camera();
  light();
  check(denied.start == -1. and denied.end == 0.);
}
