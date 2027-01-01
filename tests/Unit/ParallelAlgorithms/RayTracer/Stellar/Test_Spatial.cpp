// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "SyntheticIndex.hpp"

#include <algorithm>
#include <barrier>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <thread>
#include <unistd.h>

namespace {
using namespace stellar;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Spatial regression");
}
template <class F>
void rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}
Vector unit(Vector v) {
  const double n = std::hypot(v[0], v[1], v[2]);
  for (auto& x : v)
    x /= n;
  return v;
}
void compare(const Spatial& sky, const std::vector<Source>& rows,
             const Rotation& field, Vector center, double r, Statistics& counts,
             size_t batch = 0) {
  Scratch scratch(batch ? batch : rows.size());
  std::vector<Id> actual, expected, inside;
  for (const auto& row : rows) {
    Vector d{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        d[i] += field[i][j] * row.direction[j];
    d = unit(d);
    for (int i = 0; i < 3; ++i)
      d[i] -= center[i];
    if (std::hypot(d[0], d[1], d[2]) <= r)
      inside.push_back(row.id);
    if (std::max({std::abs(d[0]), std::abs(d[1]), std::abs(d[2])}) <=
        r + 1.e-12)
      expected.push_back(row.id);
  }
  check(sky.visit(field, center, r, scratch, counts, [&](const Source& row) {
    actual.push_back(row.id);
    return true;
  }));
  check(std::is_sorted(actual.begin(), actual.end()));
  check(actual == expected && std::includes(actual.begin(), actual.end(),
                                            inside.begin(), inside.end()));
}
}  // namespace
int main() {
  using namespace stellar;
  std::vector<Source> rows;
  auto add = [&](Vector p) {
    rows.push_back({(Id{1} << 63) + rows.size(), p, {1, 2, 3}});
  };
  for (int i = 0; i < 512; ++i)
    add({1, 0, 0});
  for (double s : {-1., 1.}) {
    add({0, 0, s});
    add({0, s, 0});
    add({-1, s * 1.e-15, 0});
  }
  std::mt19937_64 gen(179);
  std::uniform_real_distribution<double> u(-1, 1);
  for (int i = 0; i < 4096; ++i)
    add(unit({u(gen), u(gen), u(gen)}));
  auto sky = Spatial::fixture(rows);
  auto tmp = std::filesystem::temp_directory_path() /
             ("persist-" + std::to_string(getpid()));
  check(std::filesystem::create_directories(tmp / "sky"));
  auto source = tmp / "sky/manifest.json";
  std::ofstream(source) << "fixture";
  auto persisted = [&](auto& handle, auto& field, auto name) {
    auto r = SyntheticIndex::write(*handle, source, tmp / name, manifest_pin,
                                   payload_pin, 100000);
    return SyntheticIndex::fixture(tmp / name / "SyntheticSky.yaml",
                                   r.descriptor, field);
  };
  auto disk = persisted(sky, rows, "general");
  Statistics other;
  Statistics counts;
  const Vector x{1, 0, 0};
  const double boundary = std::sqrt(2.);
  for (double r : {0., std::nextafter(boundary, 0.), boundary,
                   std::nextafter(boundary, 2.), 2.}) {
    compare(*sky, rows, identity_rotation, x, r, counts);
    compare(*disk, rows, identity_rotation, x, r, other, 17);
  }
  for (int i = 512; i < 518; ++i)
    compare(*sky, rows, identity_rotation, rows[i].direction, 1.e-13, counts);
  for (int i = 0; i < 100; ++i)
    compare(*sky, rows, i % 2 ? camera_a : identity_rotation,
            unit({u(gen), u(gen), u(gen)}), .5 * (u(gen) + 1.), counts);
  // Exercise pruning for narrow caps, including a pole and the wrap seam.
  for (const auto& center :
       {Vector{0, 0, 1}, Vector{-1, 0, 0}, Vector{1, 0, 0}}) {
    const Vector near = unit({center[0], .00025, center[2]});
    auto field = rows;
    field.push_back({(Id{1} << 63) + field.size(), near, {1, 1, 1}});
    auto index = Spatial::fixture(field);
    auto narrow = persisted(index, field, std::to_string(other.queries));
    const double chord = std::hypot(center[0] - near[0], center[1] - near[1],
                                    center[2] - near[2]);
    for (double r :
         {std::nextafter(chord, 0.), chord, std::nextafter(chord, 1.)}) {
      compare(*index, field, identity_rotation, center, r, counts);
      compare(*narrow, field, identity_rotation, center, r, other);
    }
  }
  std::filesystem::remove_all(tmp);
  Statistics wide;
  compare(*sky, rows, camera_a, {0, 1, 0}, 2., wide);
  check(wide.examined == rows.size() && wide.delivered == rows.size());
  std::cout << "wide visits " << wide.visits << " examined " << wide.examined
            << " delivered " << wide.delivered << "\n";
  compare(*Spatial::fixture({}), {}, camera_a, x, 0, counts);
  std::cout << "brute comparisons " << counts.queries << " visits "
            << counts.visits << " examined " << counts.examined << " peak "
            << counts.high_water << "\n";
  Scratch exact(512);
  auto query = [&](Scratch& work, auto emit) {
    return sky->visit(identity_rotation, x, 0, work, counts, emit);
  };
  auto yes = [](const auto&) { return true; };
  size_t callbacks = 0;
  for (size_t n : {1, 2, 7, 511, 512}) {
    Scratch batch(n);
    for (auto& tree : {sky, disk}) {
      Statistics log{};
      size_t next = 0;
      auto visit = [&](auto callback) {
        return tree->visit(identity_rotation, x, 0, batch, log, callback);
      };
      check(!visit([&](const Source&) { return ++next < 510; }));
      next = 0;
      rejects([&] {
        visit([&](const Source&) {
          if (++next == 511)
            throw std::runtime_error("late");
          return true;
        });
      });
      check(next == 511);
      next = 0;
      check(visit([&](const Source& star) {
        check(star.id == rows.at(next++).id);
        return true;
      }));
      check(next == 512 && log.high_water == n && log.max_hits == 512);
    }
  }
  Scratch zero(0);
  rejects([&] { query(zero, yes); });
  check(callbacks == 0);
  check(!query(exact, [&](const auto&) {
    ++callbacks;
    return false;
  }));
  check(callbacks == 1);
  rejects([&] {
    query(exact,
          [](const auto&) -> bool { throw std::runtime_error("cancel"); });
  });
  rejects(
      [&] { query(exact, [&](const auto&) { return query(exact, yes); }); });
  check(query(exact, yes));
  rejects([] { Scratch invalid(100001); });
  rejects([&] { sky->visit(camera_a, {}, 0, exact, counts, yes); });
  rejects([&] { sky->visit({}, x, 0, exact, counts, yes); });
  for (double r : {-1., 3., std::numeric_limits<double>::quiet_NaN()})
    rejects([&] { sky->visit(identity_rotation, x, r, exact, counts, yes); });
  auto bad = rows.front();
  rejects([&] { Spatial::fixture(std::array{bad, bad}); });
  bad.id = 1;
  rejects([&] { Spatial::fixture(std::array{bad}); });
  bad = rows.front();
  bad.direction = {};
  rejects([&] { Spatial::fixture(std::array{bad}); });
  char dir[] = "/tmp/stellar-spatial-XXXXXX";
  check(mkdtemp(dir) != nullptr);
  const auto path = std::filesystem::path(dir) / "manifest.json";
  std::ofstream(path) << "{}";
  rejects([&] {
    Spatial::open(path, Spatial::startup_budget - 1, manifest_pin, payload_pin);
  });
  rejects([&] {
    Spatial::open(path, Spatial::startup_budget, manifest_pin, payload_pin);
  });
  std::filesystem::remove(path);
  std::filesystem::remove(dir);
  std::barrier meet(2);
  auto reader = [&, owner = sky] {
    check(owner.get() == sky.get());
    Scratch work(512);
    Statistics local;
    check(owner->visit(identity_rotation, x, 0, work, local, [&](const auto&) {
      if (local.delivered == 1)
        meet.arrive_and_wait();
      return true;
    }));
    check(local.delivered == 512);
  };
  std::thread second(reader);
  reader();
  second.join();
  auto one = Spatial::fixture(std::span(rows).first(1));
  std::weak_ptr<const Spatial> lifetime = one;
  std::vector<Site> sites;
  for (double offset : {0., 3.}) {
    for (Vector a : {Vector{0, 0, 0}, Vector{1, 0, 0}, Vector{0, 1, 0}})
      sites.push_back({sites.size(),
                       6 + offset + a[0],
                       6 + a[1],
                       {State::valid, {1, .01 * a[0], .01 * a[1]}}});
  }
  Settings settings{20, 20, 100, {0, 0, 20, 20}, {-4, -4, 24, 24}};
  std::vector<Cell> cells{{1, {0, 1, 2}}, {2, {3, 4, 5}}};
  for (int repeat = 0; repeat < 2; ++repeat) {
    auto frame = render_synthetic(*one, settings, sites, cells, 1, {},
                                  identity_rotation);
    check(frame.light.images == 2);
    check(render_synthetic(*one, settings, sites, cells, 1).light.images == 0);
  }
  one.reset();
  check(lifetime.expired());
}
