// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <algorithm>
#include <chrono>
#include <ctime>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarGeometry.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/OrderedRuns.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/TileWork.hpp"
void mesh_tests(int, char**);
using namespace stellar;
using namespace stellar::tiles;
using namespace screen_tiles::stars;
namespace {
void verify(bool ok) {
  if (!ok)
    throw std::runtime_error("mesh comparison");
}
void refuses(auto fn) {
  try {
    fn();
  } catch (const std::exception&) {
    return;
  }
  throw std::runtime_error("expected refusal");
}
Layout fixture(Box d, const std::vector<Point>& p) {
  return {
      d, [&p](Box b, const auto& emit) {
        for (auto z : p)
          if (z.x >= b.left && z.x < b.right && z.y >= b.top && z.y < b.bottom)
            emit(z);
      }};
}
void faults() {
  Box d{0, 0, 4, 4};
  std::vector<Point> points{{0, .125, .125}, {1, 3, 1}, {2, 1, 3}};
  auto layout = fixture(d, points);
  // Force the first anonymous spill to fail, then restore the soft limit.
  rlimit old{};
  verify(getrlimit(RLIMIT_NOFILE, &old) == 0);
  auto low = old;
  low.rlim_cur = 0;
  std::vector<int> buffer;
  buffer.reserve(1);
  stellar::detail::OrderedRuns<int, std::less<int>> runs(buffer, 1, 2, {});
  runs.push(1);
  verify(setrlimit(RLIMIT_NOFILE, &low) == 0);
  bool failed = false;
  try {
    runs.push(2);
  } catch (const std::runtime_error&) {
    failed = true;
  }
  verify(setrlimit(RLIMIT_NOFILE, &old) == 0 && failed);
  runs.push(2);
  verify(runs.finish([](int) { return true; }));
  Limits l;
  auto make = [&](size_t bytes) {
    return Work(1, layout, d, {d}, 1, Method::HybridBeam, false, l, bytes);
  };
  size_t bytes = workspace(l);
  refuses([&] { make(bytes - 1); });
  refuses([&] { checked(SIZE_MAX, 2); });
  refuses([&] { sum(SIZE_MAX, 1); });
  l.scratch--;
  refuses([&] { make(bytes); });
  ++l.scratch;
  Supply supply;
  auto first = make(bytes);
  first.run({1, 0, 0}, supply);
  refuses([&] { first.finish(); });
  auto before = first.cells(0);
  first.invalidate();
  refuses([&] { first.run({1, 1, 0}, supply); });
  points.push_back({3, 1, 1});
  auto next = Work(2, layout, d, {d}, 1, Method::HybridBeam);
  next.run({2, 0, 0}, supply);
  verify(next.cells(0) != before && next.cells(0) == certify(layout, d).cells);
  supply.server = [](size_t) { return 0; };
  supply.key = [](size_t i) { return Id(i); };
  supply.position = [&](size_t i) { return points.at(i); };
  std::vector<Site> cache;
  for (const auto& v : points)
    cache.push_back({v.rank, v.x, v.y, {}});
  supply.answer = [&](size_t i) { return cache.at(i); };
  auto moved = make(bytes);
  moved.run({1, 0, 0}, supply);
  cache[0].x += 0x1p-32;
  refuses([&] { moved.run({1, 1, 0}, supply); });
  cache[0].x -= 0x1p-32;
  supply.settings = [&](size_t) {
    Settings s{4, 4, 5., d, d};
    s.hybrid = HybridBeam{[](Id) { return Primary{}; }};
    return s;
  };
  next.run({2, 1, 0}, supply);
  next.run({2, 2, 0}, supply);
  refuses([&] { next.run({2, 3, 0}, supply); });  // no reader lease
  refuses([&] { next.finish(); });
  for (auto ticket : {Ticket{0, 0, 0}, Ticket{1, 1, 0}, Ticket{1, 0, 1}}) {
    auto bad = make(bytes);
    refuses([&] { bad.run(ticket, supply); });
  }
  auto duplicate = make(bytes);
  duplicate.run({1, 0, 0}, supply);
  refuses([&] { duplicate.run({1, 0, 0}, supply); });
  supply.sky = Spatial::fixture({});
  bool emitted = false;
  supply.collect = [&](size_t, Result&&) { emitted = true; };
  l.traffic = 0;
  auto full = make(bytes);
  for (size_t i = 0; i < 3; ++i)
    full.run({1, i, 0}, supply);
  refuses([&] { full.run({1, 3, 0}, supply); });
  verify(!emitted);
  l.traffic = 32;
  auto good = make(bytes);
  for (size_t i = 0; i < 6; ++i)
    good.run({1, i, 0}, supply);
  good.finish();
  verify(emitted);
  std::cout << "sizes " << sizeof(Packet) << " " << sizeof(Triangle) << " "
            << sizeof(Site) << " " << sizeof(Deposit) << " " << bytes << "\n";
}
void cases() {
  Box d{0, 0, 32, 32}, r{16, 16, 17, 17};
  Point a{0, 14, 15}, b{1, 19, 15}, c{2, 15, 18};
  verify(owns(r, a, b, c));
  a.x -= 0x1p-32;
  verify(!owns(r, a, b, c));
  a.x += 0x1p-31;
  verify(owns(r, a, b, c));
  b.y -= 0x1p-32;
  verify(!owns(r, a, b, c));
  std::vector<Point> p{{0, 2, 2}, {1, 30, 2}, {2, 16, 30}};
  auto view = fixture(d, p);
  // Empty band has no owned disks. Global centroid (16,11 1/3)
  // belongs to the empty pixel, with all three sites outside it.
  Box q{16, 11, 17, 12};
  auto m = certify(view, q, 0);
  verify(m.rounds >= 5 && m.cells == std::vector<Key>{{0, 1, 2}});
  refuses([&] { certify(view, q, 0, 2); });
  p.push_back({3, 16, 1});  // outside the old face and inside its disk
  auto fresh = certify(view, d);
  verify(std::find(fresh.cells.begin(), fresh.cells.end(), Key{0, 1, 2}) ==
         fresh.cells.end());
  std::reverse(p.begin(), p.end());
  verify(certify(view, d).cells == fresh.cells);
  p = {{0, 1, 1}, {1, 31, 1}, {2, 31, 31}, {3, 1, 31}};
  auto square = certify(view, d);
  verify(square.cells == std::vector<Key>{{0, 1, 2}, {0, 2, 3}});
  p.push_back({4, 16, 1 + 0x1p-32});
  auto thin = certify(view, d);
  for (auto k : thin.cells) {
    auto [i, j, l] = k;
    auto z = p[i], s = p[j], t = p[l];
    for (auto h : p) {
      auto row = [&](Point v) {
        long double x = v.x - h.x, y = v.y - h.y;
        return std::array<long double, 3>{x, y, x * x + y * y};
      };
      auto u = row(z), v = row(s), w = row(t);
      auto det = u[2] * (v[0] * w[1] - v[1] * w[0]) +
                 v[2] * (w[0] * u[1] - w[1] * u[0]) +
                 w[2] * (u[0] * v[1] - u[1] * v[0]);
      verify(det * ((s.x - z.x) * (t.y - z.y) - (s.y - z.y) * (t.x - z.x)) <=
             0);
    }
  }
  p.push_back({5, 1, 1});
  refuses([&] { certify(view, d); });
  p = {{0, 1, 1}, {1, 2, 2}, {2, 3, 3}};
  refuses([&] { certify(view, d); });
}
using Clock = std::chrono::steady_clock;
void compare(const SamplePlan& plan, int width) {
  auto view = geometry_view(plan);
  auto count = plan.counts();
  auto start = Clock::now();
  auto cpu = std::clock();
  auto whole = certify(view, view.domain, 0, count.sites);
  auto mid = Clock::now();
  auto split = std::clock();
  std::vector<Key> all;
  for (size_t i = 0; i < count.tiles; ++i) {
    auto r = ownership(view.domain, plan.output(), plan.tile(i));
    auto local = certify(view, r, width);
    std::cout << "tile " << i << " " << local.band << " " << local.rounds << " "
              << local.peak << " " << local.generated << " " << local.covering
              << " " << local.cells.size() << "\n";
    all.insert(all.end(), local.cells.begin(), local.cells.end());
  }
  std::sort(all.begin(), all.end());
  verify(all == whole.cells);
  std::cout << "mesh " << count.sites << " " << count.tiles << " " << width
            << " " << all.size() << " "
            << std::chrono::duration<double>(mid - start).count() << " "
            << double(split - cpu) / CLOCKS_PER_SEC << " "
            << std::chrono::duration<double>(Clock::now() - mid).count() << " "
            << double(std::clock() - split) / CLOCKS_PER_SEC << "\n";
  if (!plan.detector().full)
    verify(all.size() == 30934);
}
void archive(std::string dir) {
  std::vector<Point> p;
  std::ifstream f(dir + "/vertices");
  double x, y, z;
  Id id;
  int a, b;
  while (f >> id >> x >> y >> a >> b >> z >> z >> z)
    p.push_back({p.size(), x, y});
  verify(p.size() == 15488);
  int X = int(p[0].x) + 6, Y = int(p[0].y) + 6;
  Box d{X - 6, Y - 6, X + 38, Y + 38};
  auto view = fixture(d, p);
  view.window = {{X, Y}};
  auto whole = certify(view, d);
  std::ifstream g(dir + "/triangles");
  Key k;
  size_t i = 0;
  while (g >> id >> k[0] >> k[1] >> k[2]) {
    if (whole.cells.at(i) != k)
      std::cerr << "first difference " << dir << " " << i << "\n";
    verify(id == i && whole.cells.at(i) == k);
    ++i;
  }
  verify(i == whole.cells.size());
  std::cout << "archive " << dir << " " << i << "\n";
}
}  // namespace
void mesh_tests(int argc, char** argv) {
  std::cout << std::unitbuf;
  faults();
  cases();
  compare(SamplePlan({}), 1);
  compare(SamplePlan({33, 65, true}), 0);
  compare(SamplePlan({33, 65, true}, 16), 2);
  compare(SamplePlan({256, 144, true}), 1);
  for (int i = 1; i < argc; ++i)
    archive(argv[i]);
}
