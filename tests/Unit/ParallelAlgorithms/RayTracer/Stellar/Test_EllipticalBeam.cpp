// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <algorithm>
#include <barrier>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <random>
#include <source_location>
#include <stdexcept>
#include <thread>

#include "SyntheticSky.hpp"

namespace {
using namespace stellar;
void check(bool ok, std::source_location l = std::source_location::current()) {
  if (!ok)
    throw std::runtime_error("Ellipse assertion " + std::to_string(l.line()));
}
template <typename F>
void refuses(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}
Vector unit(double x, double y, double z = 1) {
  double l = std::hypot(x, y, z);
  return {x / l, y / l, z / l};
}
constexpr Id first = Id{1} << 63;
const Settings s{1, 1, 100, {0, 0, 1, 1}, {}};
Primary beam(double a, double b, double angle = 0) {
  const double c = std::cos(angle), d = std::sin(angle);
  return {{State::valid, {0, 0, 1}},
          {0, 1, 0},
          {{{1, 0, 0}, {0, 0, -1}}},
          {{{100 * a * c, 100 * a * d, 0}, {-100 * b * d, 100 * b * c, 0}}}};
}
void oracle() {
  std::vector<Source> rows;
  std::mt19937_64 engine(37);
  std::uniform_real_distribution<double> draw(-.12, .12);
  for (size_t i = 0; i < 20000; ++i) {
    double x = draw(engine), y = draw(engine);
    rows.push_back({first + i,
                    i < 2 ? Vector{0, 0, 1} : unit(x, y, i == 2 ? -1 : 1),
                    {1, 2, 3}});
  }
  auto sky = Spatial::fixture(rows);
  Scratch work(rows.size());
  std::cout << "family,ratio,angle,cap,queries,visits,examined,candidates,"
               "tests,hits,seconds\n";
  for (int area : {0, 1})
    for (int ratio : {1, 2, 5, 10, 100, 1000})
      for (double angle : {0., .71}) {
        const double major = area ? .002 * std::sqrt(ratio) : .04,
                     minor = major / ratio;
        auto b = beam(major, minor, angle);
        std::vector<Id> expected;
        double sum = 0;
        for (auto& row : rows) {
          auto [x, y, z] = row.direction;
          if (z <= 0)
            continue;
          double dx = (x * std::cos(angle) + y * std::sin(angle)) / (major * z);
          double dy =
              (-x * std::sin(angle) + y * std::cos(angle)) / (minor * z);
          if (std::hypot(dx, dy) <= 2) {
            expected.push_back(row.id);
            sum += std::exp(-(dx * dx + dy * dy) / .72) /
                   (.72 * std::numbers::pi * (1 - std::exp(-4 / .72))) * .0001 /
                   (major * minor);
          }
        }
        for (bool cap : {false, true}) {
          Statistics q{};
          std::vector<Id> actual;
          auto start = std::chrono::steady_clock::now();
          for (int rep = 0; rep < 16; ++rep) {
            actual.clear();
            check(sky->ellipse(
                identity_rotation, s, 0, 0, b, work, q,
                [&](const Source& r) {
                  actual.push_back(r.id);
                  return true;
                },
                cap));
            check(actual == expected);
          }
          auto time = std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - start)
                          .count();
          std::cout << area << "," << ratio << "," << angle << "," << cap << ","
                    << q.queries << "," << q.visits << "," << q.examined << ","
                    << q.candidates << "," << q.tests << "," << q.delivered
                    << "," << time << "\n";
          auto frame =
              render_elliptical(*sky, s, {[&](Id) { return b; }},
                                expected.size(), identity_rotation, cap);
          check(!frame.light.incomplete &&
                frame.light.beam_counts[0] == expected.size());
          for (size_t i = 0; i < 3; ++i)
            check(std::abs(frame.light.pixels[0][i] - (i + 1) * sum) <
                  1.e-9 * std::max(1., sum));
        }
      }
}
void edges() {
  auto b = beam(.01, .01);
  std::vector<Source> rows;
  for (double x :
       {0., .02, std::nextafter(.02, 0.), std::nextafter(.02, 1.), .03})
    rows.push_back({first + rows.size(), unit(x, 0), {1, 1, 1}});
  auto sky = Spatial::fixture(rows);
  auto render = [&](size_t count) {
    return render_elliptical(*sky, s, {[&](Id) { return b; }}, count,
                             identity_rotation);
  };
  check(render(5).statistics.delivered == 3);
  for (size_t n : {1, 2, 3})
    check(render(n).light.pixels == render(5).light.pixels);
  refuses([] { Scratch scratch(100001); });
  Scratch a(3), other(3);
  Statistics q{}, r{};
  check(!sky->ellipse(identity_rotation, s, 0, 0, b, a, q, [&](const Source&) {
    check(sky->ellipse(identity_rotation, s, 0, 0, b, other, r,
                       [](auto&) { return true; }));
    refuses([&] {
      sky->ellipse(identity_rotation, s, 0, 0, b, a, r,
                   [](auto&) { return true; });
    });
    return false;
  }));
  check(q.delivered == 1 && r.delivered == 3);
  check(sky->ellipse(identity_rotation, s, 0, 0, b, a, q,
                     [](auto&) { return true; }));
  // Concurrent visitors on one immutable handle, each with private state.
  std::barrier gate(2);
  auto reader = [&] {
    Scratch scratch(3);
    Statistics stats{};
    std::vector<Id> ids;
    check(sky->ellipse(identity_rotation, s, 0, 0, b, scratch, stats,
                       [&](const Source& star) {
                         if (ids.empty())
                           gate.arrive_and_wait();
                         ids.push_back(star.id);
                         return true;
                       }));
    check(ids == std::vector<Id>{first, first + 1, first + 2});
  };
  std::thread second(reader);
  reader();
  second.join();
  b = beam(-.02, .01);
  size_t hits = 0;
  render_elliptical(
      *sky, s,
      {[&](Id) { return b; },
       [&](const Deposit& d) {
         check(d.transfer.parity == -1 && d.transfer.mu == .5);
         if (d.source == first + 4)
           check(std::abs(d.transfer.dx + 1.5) < 1.e-12 &&
                 std::abs(d.weight - std::exp(-2.25 / .72) /
                                         (.72 * std::numbers::pi *
                                          (1 - std::exp(-4 / .72)))) < 1.e-12);
         ++hits;
       }},
      5, identity_rotation);
  check(hits == 5);
  b.columns[1][0] = .5;
  check(render(5).statistics.delivered == 5);
  // The off-diagonal term moves this star across the radial boundary.
  auto sheared = Spatial::fixture(
      std::vector<Source>{{first, unit(.019, .012), {1, 2, 3}}});
  auto hits_for = [&] {
    return render_elliptical(*sheared, s, {[&](Id) { return b; }}, 1,
                             identity_rotation)
        .statistics.delivered;
  };
  b = beam(.01, .01);
  check(hits_for() == 0);
  b.columns[1][0] = .5;
  check(hits_for() == 1);
  b = beam(.4, .4);
  const auto wide = render(5);
  check(wide.statistics.full_scans == 0 and wide.statistics.delivered == 5);
  b = beam(80, 1);
  check(render(5).statistics.full_scans == 1);
  b = beam(.4, .4);
  check(render_elliptical(*sky, s, {[&](Id) { return b; }}, 5,
                          identity_rotation, true)
            .statistics.delivered == 5);
  b = beam(1.e-8, 1.e-8);
  check(render(5).light.mask[0] == singular);
  b = beam(.01, 1.e-9);
  check(render(5).light.mask[0] == singular);
  b = beam(0, 0);
  check(render(5).light.incomplete);
  b.sky.state = State::captured;
  check(render(5).light.mask[0] == capture);
  b.sky.state = State::unavailable;
  check(render(5).light.mask[0] == missing);
  b = beam(.01, .01);
  b.launch[1] = 0;
  check(render(5).light.mask[0] == numerical);
  b = beam(.01, .01);
  check(render_elliptical(*Spatial::fixture({}), s, {[&](Id) { return b; }}, 0)
            .statistics.delivered == 0);
  std::vector<Source> dense(pair_limit + 1, {first, {0, 0, 1}, {1, 1, 1}});
  for (size_t i = 0; i < dense.size(); ++i)
    dense[i].id += i;
  auto frame =
      render_elliptical(*Spatial::fixture(dense), s, {[&](Id) { return b; }},
                        4095, identity_rotation);
  check(frame.light.beam_counts[0] == dense.size() &&
        frame.statistics.high_water == 4095);
}
void off_axis() {
  Settings two{2, 1, 100, {0, 0, 2, 1}, {}};
  // Map north to the longitude seam. Identical sky centers at both
  // receivers deliberately mimic a fold with opposite local parity.
  Rotation rotate{{{0, 0, -1}, {0, 1, 0}, {1, 0, 0}}};
  std::vector<Source> rows{{first, unit(0, .001), {1, 0, 0}},
                           {first + 1, unit(0, -.001), {1, 0, 0}}};
  auto sky = Spatial::fixture(rows);
  auto make = [](Id i) {
    auto b = beam(.01, .01);
    b.launch = unit(double(i) - .5, 100, 0);
    b.axes[0] = {b.launch[1], -b.launch[0], 0};
    b.sky.direction = {-1, 0, 0};
    b.columns[0] = {0, i ? 1. : -1., 0};
    b.columns[1] = {0, 0, 1};
    return b;
  };
  auto frame = render_elliptical(*sky, two, {make}, 2, rotate);
  check(frame.statistics.delivered == 4);
  const double dx = .001 * (10000 + .25) / 100;
  const double expected = 2 * std::exp(-dx * dx / .72) /
                          (.72 * std::numbers::pi * (1 - std::exp(-4 / .72)));
  for (auto v : frame.light.pixels)
    check(std::abs(v[0] - expected) < 1.e-12);
}
}  // namespace
int main() {
  edges();
  off_axis();
  oracle();
}
